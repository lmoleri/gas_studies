// Garfield++ gas study — where does an electron have its first collision?
//
// Question : an electron is born in a gas (Ar:CO2 93:7 by default) at 1 bar with
//            a known kinetic energy and an isotropic direction, in a uniform
//            electric field.  How far does it travel before its first collision,
//            what energy does it have when it gets there, and which way does it
//            go afterwards?
//
// Geometry : none.  The field is a uniform ComponentConstant along z inside a
//            box that exists only to bound the tracking — it is sized from the
//            mean free path so that essentially no electron ever reaches it.
//            The gas is, for the purposes of this study, unbounded.
//
//                              ^ z, and the force on the electron
//                              |
//                    . . . . . e- . . . . .     launched at the origin, t = 0,
//                              |                energy E0, isotropic direction
//
//            The electron charge is negative, so to push electrons toward +z the
//            component field is set to Ez = -|E|.
//
// Physics  : pure microscopic tracking (AvalancheMicroscopic::DriftElectron).
//            No gas table is generated or loaded: MediumMagboltz::Initialise()
//            builds the collision-rate tables straight from the Magboltz
//            cross-section database, which is all microscopic tracking needs.
//            That is why a full scan runs in minutes instead of the hours the
//            THGEM projects in this workspace spend on GenerateGasTable().
//
//            Secondaries are not transported (DriftElectron, not
//            AvalancheElectron): this is a single-electron kinematics study, not
//            a gain measurement.  Ionising collisions are still recorded, with
//            their collision type, when the field is strong enough to reach the
//            15.8 eV threshold between collisions.
//
// Data     : every real collision is captured through
//            AvalancheMicroscopic::SetUserHandleCollision.  Garfield calls that
//            handle only for real collisions — the null-collision "continue"
//            sits above the call site — so no filtering is needed here.
//
//            The handle's arguments, verified against Garfield's
//            TransportElectron (the no-B-field gas path):
//              x, y, z, t     the collision point and time (the coordinates are
//                             updated to the end of the free flight before the
//                             handle is called)
//              e0             energy just BEFORE the collision  <- the observable
//              e1             energy just AFTER the collision
//              (dx0,dy0,dz0)  UNIT direction at the START of the free flight,
//                             not immediately before the collision
//              (dx1,dy1,dz1)  UNIT direction AFTER the collision <- the observable
//            (In the semiconductor path these last two are momenta rather than
//            unit vectors.  In a gas they are unit vectors — MediumMagboltz's
//            ElectronCollision rotates a unit vector.)
//
//            The direction immediately before the collision is not handed to us,
//            and at 50 kV/cm the electron gains >10 eV over a single free flight,
//            so the start-of-flight direction is not a usable stand-in.  It is
//            reconstructed with Garfield's own equation of motion — see
//            CollisionCollector::Handle.
//
// Scan     : the outer product of source.initial_energies_eV and
//            scan.field_kv_per_cm.  The gas is initialised once and reused for
//            every point; only the field changes.
//
// Units    : cm / ns / eV internally (Garfield's own).  Everything written out
//            uses micrometres for length, nanoseconds for time, eV for energy
//            and degrees for angles.

#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TROOT.h>
#include <TRandom.h>
#include <TStyle.h>
#include <TTree.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <ctime>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/FundamentalConstants.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "nlohmann/json.hpp"

namespace fs = std::filesystem;

namespace {

using Garfield::AvalancheMicroscopic;
using Garfield::ComponentConstant;
using Garfield::MediumMagboltz;
using Garfield::Sensor;
using json = nlohmann::json;

// ─── Unit helpers ─────────────────────────────────────────────────────────────

constexpr double kCmToUm = 1.e4;      // 1 cm = 1e4 um
constexpr double kUmToCm = 1.e-4;
constexpr double kNmToUm = 1.e-3;

// Speed [cm/ns] of an electron of kinetic energy e [eV].  This is Garfield's own
// "c1" prefactor from TransportElectron: v = c * sqrt(2 e / m_e c^2).
inline double SpeedFromEnergy(const double e) {
  return Garfield::SpeedOfLight *
         std::sqrt(2. * std::max(e, 0.) / Garfield::ElectronMass);
}

// ─── Configuration ────────────────────────────────────────────────────────────

struct GasConfig {
  std::string gas1 = "ar";
  double frac1 = 93.0;                 // [%]
  std::string gas2 = "co2";
  double temperatureK = 293.15;
  double pressureTorr = 750.06;        // 1 bar (not 1 atm = 760 Torr)
  bool enableThermalMotion = true;
  bool enablePenning = false;
  // Ceiling of the collision-rate table.  This is NOT a speed knob here — the
  // null-collision rate is set by a low-energy CO2 resonance, not by the ceiling
  // — but it does set the table's energy grid spacing, so a tighter ceiling
  // means a better-resolved rate near the launch energies.  60 eV leaves ~3.5x
  // headroom over the highest energy seen in a 50 kV/cm run (17 eV); Garfield
  // raises it automatically if an electron ever exceeds it.
  double maxElectronEnergyEV = 60.0;
};

// How the initial direction is drawn.
enum class Emission { Isotropic, ForwardHemisphere, AlongField };

struct SourceConfig {
  std::vector<double> energiesEV{0.5, 1.0, 2.0, 3.0};
  Emission emission = Emission::Isotropic;
};

struct ScanConfig {
  std::vector<double> fieldsKvcm{0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0};
};

struct VolumeConfig {
  double boxHalfSizeUm = 0.;      // 0 = auto from the mean free path
  double boxMfpFactor = 25.0;     // auto: half-size = factor x lambda(E0)
  double boxMinHalfSizeUm = 10.0; // floor for the auto size
};

struct SimulationConfig {
  std::size_t nPrimaries = 20000;
  std::size_t collisionsPerElectron = 5;   // recorded per electron; also sets the time budget
  double timeWindowNs = 0.;                // 0 = auto from the collision rate
  // Multiplies the time budget: t_max = safety x N / rate(E0).  1.5 leaves ample
  // headroom (a Poisson mean of 1.5N reaches N ~93% of the time) while 3.0 was
  // simulating ~4.5x the requested collisions and dominated the runtime.
  double timeWindowSafety = 1.5;
  bool enableRknSteps = false;
  unsigned int randomSeed = 0;
  std::size_t maxCollisionRows = 2000000;  // cap on the collisions TTree
};

struct AnalysisConfig {
  double referenceThicknessNm = 100.0;  // the "does it collide within 100 nm?" scale
  double distanceHistMaxUm = 0.;        // 0 = auto (5 x lambda)
  int distanceHistBins = 400;
  int energyHistBins = 400;
  int angleHistBins = 100;
  // Zero-field validation pass — the yardstick for the whole chain.  See
  // ValidateMeanFreePath.
  bool validateMeanFreePath = true;
  std::size_t validationPrimaries = 5000;
  double validationTolerancePct = 5.0;
};

struct Config {
  GasConfig gas;
  SourceConfig source;
  ScanConfig scan;
  VolumeConfig volume;
  SimulationConfig simulation;
  AnalysisConfig analysis;
};

// ─── Small helpers (ported from projects/double_THGEM/src/dthgem_sim.cc) ───────

std::string FormatNumber(double v, int precision = 4) {
  std::ostringstream ss;
  ss << std::fixed << std::setprecision(precision) << v;
  std::string s = ss.str();
  if (s.find('.') != std::string::npos) {
    s.erase(s.find_last_not_of('0') + 1);
    if (!s.empty() && s.back() == '.') s.pop_back();
  }
  return s.empty() ? "0" : s;
}

std::string FileSafeNumber(double v) {
  std::string s = FormatNumber(v);
  std::replace(s.begin(), s.end(), '.', 'p');
  std::replace(s.begin(), s.end(), '-', 'm');
  return s;
}

void EnsureDirectory(const fs::path& p) { fs::create_directories(p); }

double Mean(const std::vector<double>& v) {
  if (v.empty()) return 0.;
  return std::accumulate(v.begin(), v.end(), 0.) / static_cast<double>(v.size());
}

double Rms(const std::vector<double>& v, const double mean) {
  if (v.size() < 2) return 0.;
  double s = 0.;
  for (const double x : v) s += (x - mean) * (x - mean);
  return std::sqrt(s / static_cast<double>(v.size() - 1));
}

double Sem(const double rms, const std::size_t n) {
  return n < 2 ? 0. : rms / std::sqrt(static_cast<double>(n));
}

std::string DriftStatusToString(const int st) {
  switch (st) {
    case Garfield::StatusAlive: return "alive";
    case Garfield::StatusLeftDriftArea: return "left drift area";
    case Garfield::StatusTooManySteps: return "too many steps";
    case Garfield::StatusCalculationAbandoned: return "calculation abandoned";
    case Garfield::StatusLeftDriftMedium: return "left drift medium";
    case Garfield::StatusAttached: return "attached";
    case Garfield::StatusSharpKink: return "sharp kink";
    case Garfield::StatusRecombined: return "recombined";
    case Garfield::StatusHitPlane: return "hit plane";
    case Garfield::StatusBelowTransportCut: return "below transport cut";
    case Garfield::StatusOutsideTimeWindow: return "outside time window";
    default: return "status " + std::to_string(st);
  }
}

std::string CollisionTypeToString(const int t) {
  switch (t) {
    case Garfield::ElectronCollisionTypeElastic: return "elastic";
    case Garfield::ElectronCollisionTypeIonisation: return "ionisation";
    case Garfield::ElectronCollisionTypeAttachment: return "attachment";
    case Garfield::ElectronCollisionTypeInelastic: return "inelastic";
    case Garfield::ElectronCollisionTypeExcitation: return "excitation";
    case Garfield::ElectronCollisionTypeSuperelastic: return "superelastic";
    case Garfield::ElectronCollisionTypeVirtual: return "virtual";
    default: return "type " + std::to_string(t);
  }
}

// ─── JSON reading (ported from dthgem_sim.cc) ─────────────────────────────────

[[noreturn]] void ThrowJsonTypeError(const std::vector<std::string>& path,
                                     const std::string& expected) {
  std::string p;
  for (const auto& s : path) p += (p.empty() ? "" : ".") + s;
  throw std::runtime_error("Config key '" + p + "' must be " + expected + ".");
}

const json* FindMember(const json& obj, std::string_view key,
                       const std::vector<std::string>& path) {
  if (!obj.is_object()) ThrowJsonTypeError(path, "an object");
  const auto it = obj.find(key);
  return it == obj.end() || it->is_null() ? nullptr : &(*it);
}

const json* FindSection(const json& obj, std::string_view key) {
  return FindMember(obj, key, {std::string(key)});
}

double ReadDouble(const json& obj, std::string_view sec, std::string_view key,
                  const double fb) {
  const auto* v = FindMember(obj, key, {std::string(sec), std::string(key)});
  if (!v) return fb;
  if (!v->is_number()) ThrowJsonTypeError({std::string(sec), std::string(key)}, "a number");
  return v->get<double>();
}

int ReadInt(const json& obj, std::string_view sec, std::string_view key, const int fb) {
  const auto* v = FindMember(obj, key, {std::string(sec), std::string(key)});
  if (!v) return fb;
  if (!v->is_number_integer()) ThrowJsonTypeError({std::string(sec), std::string(key)}, "an integer");
  return v->get<int>();
}

std::size_t ReadSizeT(const json& obj, std::string_view sec, std::string_view key,
                      const std::size_t fb) {
  const auto* v = FindMember(obj, key, {std::string(sec), std::string(key)});
  if (!v) return fb;
  if (!v->is_number_integer() || v->get<long long>() < 0)
    ThrowJsonTypeError({std::string(sec), std::string(key)}, "a non-negative integer");
  return static_cast<std::size_t>(v->get<long long>());
}

bool ReadBool(const json& obj, std::string_view sec, std::string_view key, const bool fb) {
  const auto* v = FindMember(obj, key, {std::string(sec), std::string(key)});
  if (!v) return fb;
  if (!v->is_boolean()) ThrowJsonTypeError({std::string(sec), std::string(key)}, "a boolean");
  return v->get<bool>();
}

std::string ReadString(const json& obj, std::string_view sec, std::string_view key,
                       const std::string& fb) {
  const auto* v = FindMember(obj, key, {std::string(sec), std::string(key)});
  if (!v) return fb;
  if (!v->is_string()) ThrowJsonTypeError({std::string(sec), std::string(key)}, "a string");
  return v->get<std::string>();
}

std::vector<double> ReadDoubleArray(const json& obj, std::string_view sec,
                                    std::string_view key,
                                    const std::vector<double>& fb) {
  const auto* v = FindMember(obj, key, {std::string(sec), std::string(key)});
  if (!v) return fb;
  if (!v->is_array()) ThrowJsonTypeError({std::string(sec), std::string(key)}, "an array of numbers");
  std::vector<double> out;
  for (const auto& e : *v) {
    if (!e.is_number())
      ThrowJsonTypeError({std::string(sec), std::string(key)}, "an array of numbers");
    out.push_back(e.get<double>());
  }
  if (out.empty())
    throw std::runtime_error("Config key '" + std::string(sec) + "." + std::string(key) +
                             "' must contain at least one value.");
  return out;
}

json ReadJsonFile(const fs::path& p) {
  std::ifstream f(p);
  if (!f) throw std::runtime_error("Could not open " + p.string());
  json j;
  try {
    f >> j;
  } catch (const std::exception& e) {
    throw std::runtime_error("Could not parse " + p.string() + ": " + e.what());
  }
  return j;
}

void WriteJsonFile(const fs::path& p, const json& payload) {
  std::ofstream f(p);
  if (!f) throw std::runtime_error("Could not write " + p.string());
  f << payload.dump(2) << "\n";
}

// ─── CLI ──────────────────────────────────────────────────────────────────────

struct CliOptions {
  fs::path configPath{"config/default_gas_study.json"};
  fs::path outDir{"results"};
  std::string runName;                 // empty = auto-generate
  bool dumpCrossSections = false;      // write sigma(E) and exit
};

[[noreturn]] void PrintUsageAndExit(const char* prog, const int code) {
  std::ostream& out = code == 0 ? std::cout : std::cerr;
  out << "Usage: " << prog << " [options]\n"
         "  --config <path>        JSON config file (default: config/default_gas_study.json)\n"
         "  --out    <dir>         Output directory (default: results)\n"
         "  --run-name <name>      Subdirectory name under --out (default: auto)\n"
         "  --dump-cross-sections  Write the Magboltz collision rate / cross section\n"
         "                         vs energy for the mixture, then exit.\n"
         "  --help                 Show this message\n";
  std::exit(code);
}

CliOptions ParseCli(int argc, char* argv[]) {
  CliOptions opts;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--config") {
      if (i + 1 >= argc) PrintUsageAndExit(argv[0], 1);
      opts.configPath = argv[++i];
    } else if (arg == "--out") {
      if (i + 1 >= argc) PrintUsageAndExit(argv[0], 1);
      opts.outDir = argv[++i];
    } else if (arg == "--run-name") {
      if (i + 1 >= argc) PrintUsageAndExit(argv[0], 1);
      opts.runName = argv[++i];
    } else if (arg == "--dump-cross-sections") {
      opts.dumpCrossSections = true;
    } else if (arg == "--help" || arg == "-h") {
      PrintUsageAndExit(argv[0], 0);
    } else {
      throw std::runtime_error("Unknown argument: " + arg);
    }
  }
  return opts;
}

Emission ParseEmission(const std::string& s) {
  if (s == "isotropic") return Emission::Isotropic;
  if (s == "forward_hemisphere") return Emission::ForwardHemisphere;
  if (s == "along_field") return Emission::AlongField;
  throw std::runtime_error(
      "source.emission must be one of 'isotropic', 'forward_hemisphere', "
      "'along_field' (got '" + s + "').");
}

const char* EmissionToString(const Emission e) {
  switch (e) {
    case Emission::Isotropic: return "isotropic";
    case Emission::ForwardHemisphere: return "forward_hemisphere";
    case Emission::AlongField: return "along_field";
  }
  return "isotropic";
}

Config LoadConfig(const fs::path& path) {
  if (!fs::exists(path))
    throw std::runtime_error("Config file not found: " + path.string());
  const json j = ReadJsonFile(path);
  if (!j.is_object()) throw std::runtime_error("Config root must be a JSON object.");
  Config cfg;

  if (const auto* g = FindSection(j, "gas")) {
    cfg.gas.gas1 = ReadString(*g, "gas", "gas1", cfg.gas.gas1);
    cfg.gas.frac1 = ReadDouble(*g, "gas", "gas1_fraction_pct", cfg.gas.frac1);
    cfg.gas.gas2 = ReadString(*g, "gas", "gas2", cfg.gas.gas2);
    cfg.gas.temperatureK = ReadDouble(*g, "gas", "temperature_K", cfg.gas.temperatureK);
    cfg.gas.pressureTorr = ReadDouble(*g, "gas", "pressure_Torr", cfg.gas.pressureTorr);
    cfg.gas.enableThermalMotion =
        ReadBool(*g, "gas", "enable_thermal_motion", cfg.gas.enableThermalMotion);
    cfg.gas.enablePenning = ReadBool(*g, "gas", "enable_penning", cfg.gas.enablePenning);
    cfg.gas.maxElectronEnergyEV =
        ReadDouble(*g, "gas", "max_electron_energy_eV", cfg.gas.maxElectronEnergyEV);
  }
  if (const auto* s = FindSection(j, "source")) {
    cfg.source.energiesEV = ReadDoubleArray(*s, "source", "initial_energies_eV",
                                            cfg.source.energiesEV);
    cfg.source.emission = ParseEmission(
        ReadString(*s, "source", "emission", EmissionToString(cfg.source.emission)));
  }
  if (const auto* s = FindSection(j, "scan")) {
    cfg.scan.fieldsKvcm = ReadDoubleArray(*s, "scan", "field_kv_per_cm", cfg.scan.fieldsKvcm);
  }
  if (const auto* v = FindSection(j, "volume")) {
    cfg.volume.boxHalfSizeUm = ReadDouble(*v, "volume", "box_half_size_um", cfg.volume.boxHalfSizeUm);
    cfg.volume.boxMfpFactor = ReadDouble(*v, "volume", "box_mfp_factor", cfg.volume.boxMfpFactor);
    cfg.volume.boxMinHalfSizeUm =
        ReadDouble(*v, "volume", "box_min_half_size_um", cfg.volume.boxMinHalfSizeUm);
  }
  if (const auto* s = FindSection(j, "simulation")) {
    cfg.simulation.nPrimaries = ReadSizeT(*s, "simulation", "n_primaries", cfg.simulation.nPrimaries);
    cfg.simulation.collisionsPerElectron =
        ReadSizeT(*s, "simulation", "collisions_per_electron", cfg.simulation.collisionsPerElectron);
    cfg.simulation.timeWindowNs = ReadDouble(*s, "simulation", "time_window_ns", cfg.simulation.timeWindowNs);
    cfg.simulation.timeWindowSafety =
        ReadDouble(*s, "simulation", "time_window_safety", cfg.simulation.timeWindowSafety);
    cfg.simulation.enableRknSteps = ReadBool(*s, "simulation", "enable_rkn_steps", cfg.simulation.enableRknSteps);
    cfg.simulation.randomSeed =
        static_cast<unsigned int>(ReadSizeT(*s, "simulation", "random_seed", cfg.simulation.randomSeed));
    cfg.simulation.maxCollisionRows =
        ReadSizeT(*s, "simulation", "max_collision_rows", cfg.simulation.maxCollisionRows);
  }
  if (const auto* a = FindSection(j, "analysis")) {
    cfg.analysis.referenceThicknessNm =
        ReadDouble(*a, "analysis", "reference_thickness_nm", cfg.analysis.referenceThicknessNm);
    cfg.analysis.distanceHistMaxUm =
        ReadDouble(*a, "analysis", "distance_hist_max_um", cfg.analysis.distanceHistMaxUm);
    cfg.analysis.distanceHistBins =
        ReadInt(*a, "analysis", "distance_hist_bins", cfg.analysis.distanceHistBins);
    cfg.analysis.energyHistBins = ReadInt(*a, "analysis", "energy_hist_bins", cfg.analysis.energyHistBins);
    cfg.analysis.angleHistBins = ReadInt(*a, "analysis", "angle_hist_bins", cfg.analysis.angleHistBins);
    cfg.analysis.validateMeanFreePath =
        ReadBool(*a, "analysis", "validate_mean_free_path", cfg.analysis.validateMeanFreePath);
    cfg.analysis.validationPrimaries =
        ReadSizeT(*a, "analysis", "validation_primaries", cfg.analysis.validationPrimaries);
    cfg.analysis.validationTolerancePct =
        ReadDouble(*a, "analysis", "validation_tolerance_pct", cfg.analysis.validationTolerancePct);
  }

  // ── validation ──
  if (cfg.gas.frac1 <= 0. || cfg.gas.frac1 > 100.)
    throw std::runtime_error("gas.gas1_fraction_pct must be in (0, 100].");
  if (cfg.gas.pressureTorr <= 0.) throw std::runtime_error("gas.pressure_Torr must be positive.");
  if (cfg.gas.temperatureK <= 0.) throw std::runtime_error("gas.temperature_K must be positive.");
  for (const double e : cfg.source.energiesEV)
    if (e <= 0.) throw std::runtime_error("source.initial_energies_eV must all be positive.");
  for (const double f : cfg.scan.fieldsKvcm)
    if (f < 0.) throw std::runtime_error("scan.field_kv_per_cm must all be >= 0.");
  if (cfg.simulation.nPrimaries == 0)
    throw std::runtime_error("simulation.n_primaries must be at least 1.");
  if (cfg.simulation.collisionsPerElectron == 0)
    throw std::runtime_error("simulation.collisions_per_electron must be at least 1.");
  if (cfg.volume.boxMfpFactor <= 0.)
    throw std::runtime_error("volume.box_mfp_factor must be positive.");
  if (cfg.analysis.distanceHistBins < 2 || cfg.analysis.energyHistBins < 2 ||
      cfg.analysis.angleHistBins < 2)
    throw std::runtime_error("analysis.*_bins must all be at least 2.");
  return cfg;
}

// ─── Gas ──────────────────────────────────────────────────────────────────────

// Microscopic tracking needs only the collision-rate tables, which Initialise()
// builds from the Magboltz cross-section database.  No .gas file is written,
// loaded or needed — the transport tables (drift velocity, Townsend, diffusion)
// that GenerateGasTable() spends hours on are never consulted here.
void SetupGas(MediumMagboltz& gas, const GasConfig& cfg) {
  gas.SetTemperature(cfg.temperatureK);
  gas.SetPressure(cfg.pressureTorr);
  gas.EnableThermalMotion(cfg.enableThermalMotion);
  gas.SetMaxElectronEnergy(cfg.maxElectronEnergyEV);

  if (!gas.Initialise(false))
    throw std::runtime_error("MediumMagboltz::Initialise() failed for " + cfg.gas1 + ":" + cfg.gas2);

  if (cfg.enablePenning) {
    if (!gas.EnablePenningTransfer())
      std::cerr << "  Warning: Penning transfer could not be enabled.\n";
    else
      std::cout << "  Penning transfer enabled.\n";
  }

  std::cout << "  " << cfg.gas1 << ":" << cfg.gas2 << " "
            << FormatNumber(cfg.frac1, 1) << ":" << FormatNumber(100. - cfg.frac1, 1)
            << ", " << FormatNumber(cfg.temperatureK, 2) << " K, "
            << FormatNumber(cfg.pressureTorr, 2) << " Torr ("
            << FormatNumber(cfg.pressureTorr / 750.06158, 4) << " bar)\n"
            << "  Number density: " << gas.GetNumberDensity() << " /cm3\n"
            << "  Thermal motion: " << (cfg.enableThermalMotion ? "on" : "off")
            << ", collision-rate ceiling " << FormatNumber(cfg.maxElectronEnergyEV, 1)
            << " eV, null-collision rate "
            << FormatNumber(gas.GetElectronNullCollisionRate(0), 2) << " /ns\n";
}

// Zero-field, fixed-energy mean free path [cm]: the speed divided by the total
// real collision rate.  This is the yardstick every measured first-collision
// distance is checked against.
double MeanFreePathCm(MediumMagboltz& gas, const double energyEV) {
  const double rate = gas.GetElectronCollisionRate(energyEV, 0);  // [1/ns]
  if (rate <= 0.) throw std::runtime_error("Got a collision rate <= 0 at " +
                                           FormatNumber(energyEV) + " eV.");
  return SpeedFromEnergy(energyEV) / rate;
}

void DumpCrossSections(MediumMagboltz& gas, const fs::path& outPath,
                       const double eMaxEV) {
  std::ofstream f(outPath);
  if (!f) throw std::runtime_error("Could not write " + outPath.string());
  const double density = gas.GetNumberDensity();  // [1/cm3]
  f << "energy_eV,collision_rate_per_ns,speed_cm_per_ns,mean_free_path_um,"
       "sigma_total_cm2\n";
  // Log grid from 1 meV to the table ceiling.
  constexpr int kPoints = 600;
  const double lo = std::log(1.e-3), hi = std::log(eMaxEV);
  for (int i = 0; i < kPoints; ++i) {
    const double e = std::exp(lo + (hi - lo) * i / (kPoints - 1));
    const double rate = gas.GetElectronCollisionRate(e, 0);
    const double v = SpeedFromEnergy(e);
    const double mfpUm = rate > 0. ? v / rate * kCmToUm : 0.;
    const double sigma = (rate > 0. && v > 0. && density > 0.) ? rate / (v * density) : 0.;
    f << std::scientific << std::setprecision(6)
      << e << "," << rate << "," << v << "," << mfpUm << "," << sigma << "\n";
  }
  std::cout << "  Cross sections written to: " << outPath << "\n";
}

// ─── Histogram ranges ─────────────────────────────────────────────────────────
//
// Resolved ONCE for the whole run, not per scan point.  Overlaying two points
// whose histograms have different axes silently clips the second to the first's
// range — a 50 kV/cm energy spectrum whose mean is 3.8 eV drawn on a 0-4 eV axis
// looks like a plateau instead of a peak.  One set of axes for the run makes
// every point directly comparable, which is the whole purpose of a scan.

struct HistRanges {
  double rMaxUm = 1.;    // distance-to-first-collision axis [um]
  double rMaxNm = 1000.; // the zoomed version [nm]
  double eMax = 10.;     // energy axis [eV]
  double tMax = 1.;      // time axis [ns]
};

// ─── Collision collector ──────────────────────────────────────────────────────
//
// AvalancheMicroscopic::SetUserHandleCollision takes a plain function pointer,
// so the collector has to be a file-scope singleton.  One primary is in flight
// at a time (DriftElectron transports a single electron and no secondaries), so
// a single instance is enough.

struct CollisionHit {
  double x = 0., y = 0., z = 0.;   // collision point [cm]
  double t = 0.;                   // [ns]
  double eBefore = 0., eAfter = 0.;
  int cstype = 0, level = 0;
  double inX = 0., inY = 0., inZ = 0.;    // unit direction just before
  double outX = 0., outY = 0., outZ = 0.; // unit direction just after
};

struct CollisionCollector {
  std::vector<CollisionHit> hits;   // capped at maxRecord
  std::size_t nSeen = 0;            // ALL real collisions, uncapped
  std::size_t maxRecord = 1;

  double fieldInternalZ = 0.;       // Garfield's sign-flipped Ez for electrons [V/cm]
  double tPrev = 0.;                // time at the start of the current free flight [ns]
  double eFlightStart = 0.;         // energy at the start of the current free flight [eV]

  void BeginPrimary(const double e0) {
    hits.clear();
    nSeen = 0;
    tPrev = 0.;
    eFlightStart = e0;
  }

  void Handle(const double x, const double y, const double z, const double t,
              const int cstype, const int level, const double eBefore,
              const double eAfter, const double sx, const double sy, const double sz,
              const double ox, const double oy, const double oz) {
    ++nSeen;
    if (hits.size() < maxRecord) {
      CollisionHit h;
      h.x = x; h.y = y; h.z = z; h.t = t;
      h.eBefore = eBefore; h.eAfter = eAfter;
      h.cstype = cstype; h.level = level;

      // Direction just AFTER the collision — handed to us directly, as a unit
      // vector.  Garfield only renormalises every 100 collisions, so normalise
      // defensively.
      Normalise(ox, oy, oz, h.outX, h.outY, h.outZ);

      // Direction just BEFORE the collision.  Garfield gives us the direction at
      // the START of the free flight instead, and the field has been turning and
      // accelerating the electron ever since — at 50 kV/cm that is a >10 eV
      // change over one flight, so the start direction is not a stand-in.
      // Reproduce Garfield's own equation of motion (TransportElectron):
      //     b1   = sqrt(e_start / e_before)
      //     b2   = 0.5 * c1 * dt / sqrt(e_before)
      //     k_in = k_start * b1 + E_internal * b2
      // with c1 = c * sqrt(2 / m_e) and E_internal the sign-flipped field the
      // tracker uses for electrons.  The field here is uniform and there is no
      // magnetic field, so this is exact, not an approximation.
      const double dt = std::max(t - tPrev, 0.);
      const double c1 = Garfield::SpeedOfLight * std::sqrt(2. / Garfield::ElectronMass);
      const double eb = std::max(eBefore, 1.e-20);
      const double b1 = std::sqrt(std::max(eFlightStart, 0.) / eb);
      const double b2 = 0.5 * c1 * dt / std::sqrt(eb);
      Normalise(sx * b1, sy * b1, sz * b1 + fieldInternalZ * b2, h.inX, h.inY, h.inZ);

      hits.push_back(h);
    }
    tPrev = t;
    eFlightStart = eAfter;
  }

 private:
  static void Normalise(const double x, const double y, const double z,
                        double& ox, double& oy, double& oz) {
    const double m = std::sqrt(x * x + y * y + z * z);
    if (m > 0.) { ox = x / m; oy = y / m; oz = z / m; }
    else        { ox = 0.; oy = 0.; oz = 1.; }
  }
};

CollisionCollector g_collector;

void HandleCollision(double x, double y, double z, double t, int type, int level,
                     Garfield::Medium* /*medium*/, double e0, double e1,
                     double dx0, double dy0, double dz0,
                     double dx1, double dy1, double dz1) {
  g_collector.Handle(x, y, z, t, type, level, e0, e1, dx0, dy0, dz0, dx1, dy1, dz1);
}

// ─── One scan point ───────────────────────────────────────────────────────────

struct PointSummary {
  int index = 0;
  double energyEV = 0.;
  double fieldKvcm = 0.;
  std::size_t nPrimaries = 0;
  std::size_t nCollided = 0;
  std::size_t nWithinRef = 0;      // first collision inside the reference thickness
  std::size_t nLeftBox = 0;
  std::size_t nTimeWindow = 0;
  double rFirstMeanUm = 0., rFirstRmsUm = 0., rFirstSemUm = 0.;
  double zFirstMeanUm = 0.;
  double tFirstMeanNs = 0.;
  double eFirstMean = 0., eFirstRms = 0.;
  double eAfterMean = 0.;
  double cosThetaAfterMean = 0.;
  double chiMeanDeg = 0.;
  double nCollMean = 0.;
  double lambdaAnalyticUm = 0.;
  double boxHalfUm = 0.;
  double timeWindowNs = 0.;
  double seconds = 0.;
  std::string dirName;
  // Why each trajectory ended, and what kind of collision the first one was.
  // Both should be dull: "outside time window" for essentially every electron,
  // and overwhelmingly elastic first collisions at low field.  Anything else is
  // the signal that a cap is biting.
  std::map<int, std::size_t> statusCounts;
  std::map<int, std::size_t> firstTypeCounts;
};

// Everything one scan point writes into the collisions/primaries TTrees.
struct TreeBuffers {
  // collisions
  int c_point = 0, c_primary = 0, c_icoll = 0, c_cstype = 0, c_level = 0;
  double c_e0 = 0., c_field = 0.;
  double c_x = 0., c_y = 0., c_z = 0., c_t = 0., c_r = 0., c_s = 0., c_dr = 0.;
  double c_eBefore = 0., c_eAfter = 0.;
  double c_inX = 0., c_inY = 0., c_inZ = 0.;
  double c_outX = 0., c_outY = 0., c_outZ = 0.;
  double c_cosThetaOut = 0., c_chiDeg = 0.;
  // primaries
  int p_point = 0, p_primary = 0, p_status = 0, p_ncoll = 0, p_collided = 0;
  double p_e0 = 0., p_field = 0.;
  double p_dx0 = 0., p_dy0 = 0., p_dz0 = 0.;
  double p_rFirst = 0., p_zFirst = 0., p_tFirst = 0.;
  double p_eFirst = 0., p_eAfterFirst = 0.;
  double p_cosThetaAfterFirst = 0., p_chiFirstDeg = 0.;
};

void BookCollisionTree(TTree* t, TreeBuffers& b) {
  t->Branch("point", &b.c_point, "point/I");
  t->Branch("primary", &b.c_primary, "primary/I");
  t->Branch("icoll", &b.c_icoll, "icoll/I");
  t->Branch("e0_eV", &b.c_e0, "e0_eV/D");
  t->Branch("field_kvcm", &b.c_field, "field_kvcm/D");
  t->Branch("x_um", &b.c_x, "x_um/D");
  t->Branch("y_um", &b.c_y, "y_um/D");
  t->Branch("z_um", &b.c_z, "z_um/D");
  t->Branch("t_ns", &b.c_t, "t_ns/D");
  t->Branch("r_um", &b.c_r, "r_um/D");
  t->Branch("s_um", &b.c_s, "s_um/D");
  t->Branch("dr_um", &b.c_dr, "dr_um/D");
  t->Branch("e_before_eV", &b.c_eBefore, "e_before_eV/D");
  t->Branch("e_after_eV", &b.c_eAfter, "e_after_eV/D");
  t->Branch("cstype", &b.c_cstype, "cstype/I");
  t->Branch("level", &b.c_level, "level/I");
  t->Branch("dx_in", &b.c_inX, "dx_in/D");
  t->Branch("dy_in", &b.c_inY, "dy_in/D");
  t->Branch("dz_in", &b.c_inZ, "dz_in/D");
  t->Branch("dx_out", &b.c_outX, "dx_out/D");
  t->Branch("dy_out", &b.c_outY, "dy_out/D");
  t->Branch("dz_out", &b.c_outZ, "dz_out/D");
  t->Branch("cos_theta_out", &b.c_cosThetaOut, "cos_theta_out/D");
  t->Branch("chi_deg", &b.c_chiDeg, "chi_deg/D");
}

void BookPrimaryTree(TTree* t, TreeBuffers& b) {
  t->Branch("point", &b.p_point, "point/I");
  t->Branch("primary", &b.p_primary, "primary/I");
  t->Branch("e0_eV", &b.p_e0, "e0_eV/D");
  t->Branch("field_kvcm", &b.p_field, "field_kvcm/D");
  t->Branch("dx0", &b.p_dx0, "dx0/D");
  t->Branch("dy0", &b.p_dy0, "dy0/D");
  t->Branch("dz0", &b.p_dz0, "dz0/D");
  t->Branch("n_coll", &b.p_ncoll, "n_coll/I");
  t->Branch("collided", &b.p_collided, "collided/I");
  t->Branch("status", &b.p_status, "status/I");
  t->Branch("r_first_um", &b.p_rFirst, "r_first_um/D");
  t->Branch("z_first_um", &b.p_zFirst, "z_first_um/D");
  t->Branch("t_first_ns", &b.p_tFirst, "t_first_ns/D");
  t->Branch("e_first_eV", &b.p_eFirst, "e_first_eV/D");
  t->Branch("e_after_first_eV", &b.p_eAfterFirst, "e_after_first_eV/D");
  t->Branch("cos_theta_after_first", &b.p_cosThetaAfterFirst, "cos_theta_after_first/D");
  t->Branch("chi_first_deg", &b.p_chiFirstDeg, "chi_first_deg/D");
}

// Sample the launch direction according to the configured emission mode.
void SampleDirection(const Emission mode, double& dx, double& dy, double& dz) {
  switch (mode) {
    case Emission::AlongField:
      dx = 0.; dy = 0.; dz = 1.;
      return;
    case Emission::ForwardHemisphere:
      Garfield::RndmDirection(dx, dy, dz);
      if (dz < 0.) dz = -dz;
      return;
    case Emission::Isotropic:
    default:
      Garfield::RndmDirection(dx, dy, dz);
      return;
  }
}

PointSummary RunScanPoint(MediumMagboltz& gas, const Config& cfg, const int index,
                          const double energyEV, const double fieldKvcm,
                          const HistRanges& ranges, TDirectory* pointDir,
                          TTree* collTree, TTree* primTree, TreeBuffers& buf,
                          std::size_t& collisionRows) {
  using Clock = std::chrono::steady_clock;
  const auto tStart = Clock::now();

  PointSummary sum;
  sum.index = index;
  sum.energyEV = energyEV;
  sum.fieldKvcm = fieldKvcm;
  sum.nPrimaries = cfg.simulation.nPrimaries;

  const double fieldVcm = fieldKvcm * 1.e3;
  const double lambdaCm = MeanFreePathCm(gas, energyEV);
  sum.lambdaAnalyticUm = lambdaCm * kCmToUm;

  // Tracking box.  It exists only so the tracker has an active area; it is sized
  // from the mean free path so that leaving it before the first collision is
  // vanishingly unlikely (25 lambda => e^-25).  Accelerating electrons collide
  // sooner than lambda(E0) suggests, so this is a conservative bound at every
  // field.  n_left_box in the summary is the check that it was big enough.
  double boxHalfCm = cfg.volume.boxHalfSizeUm > 0.
                         ? cfg.volume.boxHalfSizeUm * kUmToCm
                         : cfg.volume.boxMfpFactor * lambdaCm;
  boxHalfCm = std::max(boxHalfCm, cfg.volume.boxMinHalfSizeUm * kUmToCm);
  sum.boxHalfUm = boxHalfCm * kCmToUm;

  // Time budget.  Without one, a low-field electron random-walks inside the box
  // for ~(box/lambda)^2 collisions.  The window is what actually stops the
  // track; the recording cap only bounds how much is kept.
  const double rate = gas.GetElectronCollisionRate(energyEV, 0);  // [1/ns]
  double timeWindowNs = cfg.simulation.timeWindowNs > 0.
                            ? cfg.simulation.timeWindowNs
                            : cfg.simulation.timeWindowSafety *
                                  static_cast<double>(cfg.simulation.collisionsPerElectron) / rate;
  sum.timeWindowNs = timeWindowNs;

  // Uniform field along z.  The electron charge is negative, so Ez = -|E| pushes
  // electrons toward +z.  Garfield flips the sign internally for electrons, which
  // is the value the pre-collision direction reconstruction needs.
  ComponentConstant field;
  field.SetMedium(&gas);
  field.SetElectricField(0., 0., -fieldVcm);
  field.SetArea(-boxHalfCm, -boxHalfCm, -boxHalfCm, boxHalfCm, boxHalfCm, boxHalfCm);
  field.SetPotential(0., 0., 0., 0.);

  Sensor sensor(&field);
  sensor.SetArea(-boxHalfCm, -boxHalfCm, -boxHalfCm, boxHalfCm, boxHalfCm, boxHalfCm);

  AvalancheMicroscopic aval(&sensor);
  aval.EnableSignalCalculation(false);
  aval.EnableDriftLines(false);
  // The field is uniform and there is no magnetic field, so Garfield's closed-form
  // parabolic step is already exact; RKN would only cost time.  Kept as a knob.
  aval.EnableRKNSteps(cfg.simulation.enableRknSteps);
  if (cfg.simulation.enableRknSteps && index == 0) {
    // The pre-collision direction is reconstructed with Garfield's closed-form
    // step (see CollisionCollector::Handle).  With RKN on, Garfield integrates
    // the flight numerically with an adaptive number of sub-steps instead, and
    // the two no longer agree: the reconstruction then carries an error of order
    // a few degrees at 50 kV/cm.  It buys nothing here — the field is uniform
    // and there is no magnetic field, so the closed form is already exact.
    std::cerr << "  WARNING: simulation.enable_rkn_steps is on. The reconstructed\n"
                 "           pre-collision direction (dx_in/dy_in/dz_in, chi_deg)\n"
                 "           assumes the closed-form step and becomes approximate.\n";
  }
  aval.SetTimeWindow(0., timeWindowNs);
  aval.SetUserHandleCollision(HandleCollision);

  g_collector.maxRecord = cfg.simulation.collisionsPerElectron;
  g_collector.fieldInternalZ = fieldVcm;  // = -(component Ez), the tracker's value for electrons

  // ── histograms ──
  pointDir->cd();
  const double rMaxUm = ranges.rMaxUm;
  const double refUm = cfg.analysis.referenceThicknessNm * kNmToUm;
  const int nb = cfg.analysis.distanceHistBins;
  const int ne = cfg.analysis.energyHistBins;
  const int na = cfg.analysis.angleHistBins;
  const double eMaxHist = ranges.eMax;

  // Attach every histogram to this point's directory.  TH1::AddDirectory(false)
  // is set globally in main (so nothing silently latches onto whatever directory
  // happens to be current), which means the association has to be made by hand —
  // without it pointDir->Write() writes an empty directory.
  auto mk = [pointDir](const char* n, const char* t, int bins, double lo, double hi) {
    auto* h = new TH1D(n, t, bins, lo, hi);
    h->SetDirectory(pointDir);
    return h;
  };

  auto* hR = mk("h_r_first", ";distance to first collision [#mum];electrons", nb, 0., rMaxUm);
  auto* hRnm = mk("h_r_first_nm", ";distance to first collision [nm];electrons",
                        std::max(20, nb / 4), 0., ranges.rMaxNm);
  auto* hZ = mk("h_z_first", ";z of first collision [#mum];electrons", nb, -rMaxUm, rMaxUm);
  auto* hT = mk("h_t_first", ";time of first collision [ns];electrons",
                      nb, 0., ranges.tMax);
  auto* hE = mk("h_e_first", ";energy at first collision [eV];electrons", ne, 0., eMaxHist);
  auto* hEa = mk("h_e_after", ";energy after first collision [eV];electrons", ne, 0., eMaxHist);
  auto* hCos = mk("h_costheta_after", ";cos#theta_{z} after first collision;electrons", na, -1., 1.);
  auto* hChi = mk("h_chi", ";scattering angle at first collision [deg];electrons", na, 0., 180.);
  auto* hCosAll = mk("h_costheta_after_all", ";cos#theta_{z} after collision;collisions", na, -1., 1.);
  auto* hChiAll = mk("h_chi_all", ";scattering angle [deg];collisions", na, 0., 180.);
  auto* hEbAll = mk("h_e_before_all", ";energy before collision [eV];collisions", ne, 0., eMaxHist);
  auto* hNc = mk("h_ncoll", ";collisions per electron;electrons",
                       static_cast<int>(cfg.simulation.collisionsPerElectron) + 2, -0.5,
                       cfg.simulation.collisionsPerElectron + 1.5);
  auto* hCos0 = mk("h_costheta_launch", ";cos#theta_{z} at launch;electrons", na, -1., 1.);
  auto* hType = mk("h_cstype_first", ";collision type of the first collision;electrons", 8, -0.5, 7.5);

  // ── accumulators ──
  std::vector<double> rFirst, eFirst, zFirst, tFirst, eAfter, cosAfter, chi;
  rFirst.reserve(cfg.simulation.nPrimaries);
  eFirst.reserve(cfg.simulation.nPrimaries);
  double nCollSum = 0.;

  const std::size_t progressStep = std::max<std::size_t>(1, cfg.simulation.nPrimaries / 5);

  for (std::size_t i = 0; i < cfg.simulation.nPrimaries; ++i) {
    double dx = 0., dy = 0., dz = 0.;
    SampleDirection(cfg.source.emission, dx, dy, dz);
    hCos0->Fill(dz);

    g_collector.BeginPrimary(energyEV);
    aval.DriftElectron(0., 0., 0., 0., energyEV, dx, dy, dz);

    // Endpoint status of the (single) trajectory.
    int status = 0;
    if (aval.GetNumberOfElectronEndpoints() > 0) {
      double x0, y0, z0, t0, e0e, x1, y1, z1, t1, e1e;
      aval.GetElectronEndpoint(0, x0, y0, z0, t0, e0e, x1, y1, z1, t1, e1e, status);
    }
    ++sum.statusCounts[status];
    if (status == Garfield::StatusLeftDriftArea || status == Garfield::StatusLeftDriftMedium)
      ++sum.nLeftBox;
    else if (status == Garfield::StatusOutsideTimeWindow)
      ++sum.nTimeWindow;

    const auto& hits = g_collector.hits;
    nCollSum += static_cast<double>(g_collector.nSeen);
    hNc->Fill(static_cast<double>(g_collector.nSeen));

    buf.p_point = index;
    buf.p_primary = static_cast<int>(i);
    buf.p_e0 = energyEV;
    buf.p_field = fieldKvcm;
    buf.p_dx0 = dx; buf.p_dy0 = dy; buf.p_dz0 = dz;
    buf.p_ncoll = static_cast<int>(g_collector.nSeen);
    buf.p_status = status;
    buf.p_collided = hits.empty() ? 0 : 1;
    buf.p_rFirst = buf.p_zFirst = buf.p_tFirst = 0.;
    buf.p_eFirst = buf.p_eAfterFirst = 0.;
    buf.p_cosThetaAfterFirst = buf.p_chiFirstDeg = 0.;

    double prevX = 0., prevY = 0., prevZ = 0., sPath = 0.;
    for (std::size_t k = 0; k < hits.size(); ++k) {
      const auto& h = hits[k];
      const double rUm = std::sqrt(h.x * h.x + h.y * h.y + h.z * h.z) * kCmToUm;
      const double drUm = std::sqrt((h.x - prevX) * (h.x - prevX) +
                                    (h.y - prevY) * (h.y - prevY) +
                                    (h.z - prevZ) * (h.z - prevZ)) * kCmToUm;
      sPath += drUm;
      prevX = h.x; prevY = h.y; prevZ = h.z;

      const double cosOut = h.outZ;
      double cosChi = h.inX * h.outX + h.inY * h.outY + h.inZ * h.outZ;
      cosChi = std::clamp(cosChi, -1., 1.);
      const double chiDeg = std::acos(cosChi) * Garfield::RadToDegree;

      hCosAll->Fill(cosOut);
      hChiAll->Fill(chiDeg);
      hEbAll->Fill(h.eBefore);

      if (k == 0) {
        rFirst.push_back(rUm);
        zFirst.push_back(h.z * kCmToUm);
        tFirst.push_back(h.t);
        eFirst.push_back(h.eBefore);
        eAfter.push_back(h.eAfter);
        cosAfter.push_back(cosOut);
        chi.push_back(chiDeg);
        ++sum.nCollided;
        if (rUm <= refUm) ++sum.nWithinRef;
        hR->Fill(rUm);
        hRnm->Fill(rUm / kNmToUm);
        hZ->Fill(h.z * kCmToUm);
        hT->Fill(h.t);
        hE->Fill(h.eBefore);
        hEa->Fill(h.eAfter);
        hCos->Fill(cosOut);
        hChi->Fill(chiDeg);
        hType->Fill(static_cast<double>(h.cstype));
        ++sum.firstTypeCounts[h.cstype];

        buf.p_rFirst = rUm;
        buf.p_zFirst = h.z * kCmToUm;
        buf.p_tFirst = h.t;
        buf.p_eFirst = h.eBefore;
        buf.p_eAfterFirst = h.eAfter;
        buf.p_cosThetaAfterFirst = cosOut;
        buf.p_chiFirstDeg = chiDeg;
      }

      if (collisionRows < cfg.simulation.maxCollisionRows) {
        buf.c_point = index;
        buf.c_primary = static_cast<int>(i);
        buf.c_icoll = static_cast<int>(k);
        buf.c_e0 = energyEV;
        buf.c_field = fieldKvcm;
        buf.c_x = h.x * kCmToUm; buf.c_y = h.y * kCmToUm; buf.c_z = h.z * kCmToUm;
        buf.c_t = h.t;
        buf.c_r = rUm; buf.c_s = sPath; buf.c_dr = drUm;
        buf.c_eBefore = h.eBefore; buf.c_eAfter = h.eAfter;
        buf.c_cstype = h.cstype; buf.c_level = h.level;
        buf.c_inX = h.inX; buf.c_inY = h.inY; buf.c_inZ = h.inZ;
        buf.c_outX = h.outX; buf.c_outY = h.outY; buf.c_outZ = h.outZ;
        buf.c_cosThetaOut = cosOut;
        buf.c_chiDeg = chiDeg;
        collTree->Fill();
        ++collisionRows;
      }
    }
    primTree->Fill();

    if ((i + 1) % progressStep == 0 || i + 1 == cfg.simulation.nPrimaries) {
      std::cout << "    " << (i + 1) << "/" << cfg.simulation.nPrimaries
                << " primaries\n";
    }
  }

  sum.rFirstMeanUm = Mean(rFirst);
  sum.rFirstRmsUm = Rms(rFirst, sum.rFirstMeanUm);
  sum.rFirstSemUm = Sem(sum.rFirstRmsUm, rFirst.size());
  sum.zFirstMeanUm = Mean(zFirst);
  sum.tFirstMeanNs = Mean(tFirst);
  sum.eFirstMean = Mean(eFirst);
  sum.eFirstRms = Rms(eFirst, sum.eFirstMean);
  sum.eAfterMean = Mean(eAfter);
  sum.cosThetaAfterMean = Mean(cosAfter);
  sum.chiMeanDeg = Mean(chi);
  sum.nCollMean = nCollSum / static_cast<double>(cfg.simulation.nPrimaries);
  sum.seconds = std::chrono::duration<double>(Clock::now() - tStart).count();

  const double nAll = static_cast<double>(cfg.simulation.nPrimaries);
  std::cout << "    endpoints:";
  for (const auto& [st, n] : sum.statusCounts)
    std::cout << "  " << DriftStatusToString(st) << " "
              << FormatNumber(100. * static_cast<double>(n) / nAll, 1) << "%";
  std::cout << "\n    first collision:";
  if (sum.firstTypeCounts.empty()) {
    std::cout << "  (none)";
  } else {
    for (const auto& [ct, n] : sum.firstTypeCounts)
      std::cout << "  " << CollisionTypeToString(ct) << " "
                << FormatNumber(100. * static_cast<double>(n) /
                                std::max<double>(1., static_cast<double>(sum.nCollided)), 1)
                << "%";
  }
  std::cout << "\n";

  pointDir->Write("", TObject::kOverwrite);
  return sum;
}

// ─── Zero-field validation ────────────────────────────────────────────────────
//
// The yardstick for the whole chain.  At exactly zero field the electron's
// energy is constant until it collides, the collision rate is therefore constant
// at rate(E0), and the distance to the first collision is exactly exponential
// with mean lambda = v(E0) / rate(E0).  So <r_first> must reproduce lambda.
//
// This is the one comparison that validates the collision handle, the geometry,
// the unit conversions and the tracking together, and it is the only place the
// comparison is meaningful: inside the scan the field accelerates the electron
// during its free flight, so <r_first> is *supposed* to differ from lambda(E0).
//
// A residual of order 1% is expected and is not a bug: lambda is computed by
// interpolating the same rate table the tracker samples, and the table's grid
// spacing is set by gas.max_electron_energy_eV.

struct ValidationResult {
  double energyEV = 0.;
  double measuredUm = 0.;
  double semUm = 0.;
  double analyticUm = 0.;
  double deviationPct = 0.;
  double tolerancePct = 0.;
  bool ok = true;
};

std::vector<ValidationResult> ValidateMeanFreePath(MediumMagboltz& gas, const Config& cfg) {
  std::vector<ValidationResult> results;
  for (const double e0 : cfg.source.energiesEV) {
    const double lambdaCm = MeanFreePathCm(gas, e0);
    const double rate = gas.GetElectronCollisionRate(e0, 0);
    const double boxHalfCm =
        std::max(cfg.volume.boxMfpFactor * lambdaCm, cfg.volume.boxMinHalfSizeUm * kUmToCm);

    ComponentConstant field;
    field.SetMedium(&gas);
    field.SetElectricField(0., 0., 0.);
    field.SetArea(-boxHalfCm, -boxHalfCm, -boxHalfCm, boxHalfCm, boxHalfCm, boxHalfCm);
    field.SetPotential(0., 0., 0., 0.);

    Sensor sensor(&field);
    sensor.SetArea(-boxHalfCm, -boxHalfCm, -boxHalfCm, boxHalfCm, boxHalfCm, boxHalfCm);

    AvalancheMicroscopic aval(&sensor);
    aval.EnableSignalCalculation(false);
    aval.EnableDriftLines(false);
    aval.SetTimeWindow(0., 3. / rate);   // one collision is all this needs
    aval.SetUserHandleCollision(HandleCollision);

    g_collector.maxRecord = 1;
    g_collector.fieldInternalZ = 0.;

    std::vector<double> r;
    r.reserve(cfg.analysis.validationPrimaries);
    for (std::size_t i = 0; i < cfg.analysis.validationPrimaries; ++i) {
      double dx = 0., dy = 0., dz = 0.;
      SampleDirection(cfg.source.emission, dx, dy, dz);
      g_collector.BeginPrimary(e0);
      aval.DriftElectron(0., 0., 0., 0., e0, dx, dy, dz);
      if (g_collector.hits.empty()) continue;
      const auto& h = g_collector.hits.front();
      r.push_back(std::sqrt(h.x * h.x + h.y * h.y + h.z * h.z) * kCmToUm);
    }

    ValidationResult v;
    v.energyEV = e0;
    v.analyticUm = lambdaCm * kCmToUm;
    v.measuredUm = Mean(r);
    v.semUm = Sem(Rms(r, v.measuredUm), r.size());
    v.deviationPct = v.analyticUm > 0.
                         ? 100. * (v.measuredUm - v.analyticUm) / v.analyticUm : 0.;
    // Judge against whichever band is wider: the configured tolerance, or 3x the
    // statistical error of this sample.  A flat percentage alone is meaningless
    // — at 2000 primaries the SEM is already ~2%, so a 5% tolerance would fail
    // on a 2.5 sigma fluctuation and pass a real 4% bias at high statistics.
    const double semPct = v.analyticUm > 0. ? 100. * v.semUm / v.analyticUm : 0.;
    v.tolerancePct = std::max(cfg.analysis.validationTolerancePct, 3. * semPct);
    v.ok = r.size() == cfg.analysis.validationPrimaries &&
           std::abs(v.deviationPct) <= v.tolerancePct;
    std::cout << "  E0 = " << std::setw(6) << FormatNumber(e0, 2)
              << " eV:  <r_first> = " << FormatNumber(v.measuredUm, 4) << " +/- "
              << FormatNumber(v.semUm, 4) << " um   lambda = "
              << FormatNumber(v.analyticUm, 4) << " um   ("
              << FormatNumber(v.deviationPct, 2) << " %, tolerance +/-"
              << FormatNumber(v.tolerancePct, 2) << " %)  "
              << (v.ok ? "OK" : "FAIL") << "\n";
    results.push_back(v);
  }
  return results;
}

// ─── Output ───────────────────────────────────────────────────────────────────

void WriteSummaryCsv(const fs::path& path, const std::vector<PointSummary>& sums,
                     const Config& cfg) {
  std::ofstream f(path);
  if (!f) throw std::runtime_error("Could not write " + path.string());
  f << "# distances in um, times in ns, energies in eV, angles in deg\n"
    << "# reference_thickness_nm = " << FormatNumber(cfg.analysis.referenceThicknessNm) << "\n"
    << "point,e0_eV,field_kvcm,n_primaries,n_collided,collided_frac,"
       "r_first_mean_um,r_first_rms_um,r_first_sem_um,lambda_analytic_um,"
       "z_first_mean_um,t_first_mean_ns,e_first_mean_eV,e_first_rms_eV,"
       "e_after_mean_eV,cos_theta_after_mean,chi_mean_deg,"
       "frac_within_ref,n_within_ref,n_coll_mean,n_left_box,n_time_window,"
       "box_half_um,time_window_ns,seconds\n";
  for (const auto& s : sums) {
    const double n = static_cast<double>(s.nPrimaries);
    f << s.index << ","
      << FormatNumber(s.energyEV, 4) << ","
      << FormatNumber(s.fieldKvcm, 4) << ","
      << s.nPrimaries << ","
      << s.nCollided << ","
      << FormatNumber(n > 0 ? s.nCollided / n : 0., 6) << ","
      << FormatNumber(s.rFirstMeanUm, 6) << ","
      << FormatNumber(s.rFirstRmsUm, 6) << ","
      << FormatNumber(s.rFirstSemUm, 6) << ","
      << FormatNumber(s.lambdaAnalyticUm, 6) << ","
      << FormatNumber(s.zFirstMeanUm, 6) << ","
      << FormatNumber(s.tFirstMeanNs, 8) << ","
      << FormatNumber(s.eFirstMean, 6) << ","
      << FormatNumber(s.eFirstRms, 6) << ","
      << FormatNumber(s.eAfterMean, 6) << ","
      << FormatNumber(s.cosThetaAfterMean, 6) << ","
      << FormatNumber(s.chiMeanDeg, 4) << ","
      << FormatNumber(n > 0 ? s.nWithinRef / n : 0., 6) << ","
      << s.nWithinRef << ","
      << FormatNumber(s.nCollMean, 4) << ","
      << s.nLeftBox << ","
      << s.nTimeWindow << ","
      << FormatNumber(s.boxHalfUm, 4) << ","
      << FormatNumber(s.timeWindowNs, 8) << ","
      << FormatNumber(s.seconds, 2) << "\n";
  }
  std::cout << "  Summary written to: " << path << "\n";
}

void WriteSummaryTree(TDirectory* dir, const std::vector<PointSummary>& sums) {
  dir->cd();
  TTree t("points", "one entry per scan point");
  int point = 0; int nPrim = 0, nColl = 0, nWithin = 0, nLeft = 0, nTw = 0;
  double e0 = 0., field = 0., rMean = 0., rRms = 0., rSem = 0., lam = 0.;
  double zMean = 0., tMean = 0., eFirst = 0., eFirstRms = 0., eAfter = 0.;
  double cosMean = 0., chiMean = 0., ncMean = 0., boxHalf = 0., tw = 0., secs = 0.;
  t.Branch("point", &point, "point/I");
  t.Branch("e0_eV", &e0, "e0_eV/D");
  t.Branch("field_kvcm", &field, "field_kvcm/D");
  t.Branch("n_primaries", &nPrim, "n_primaries/I");
  t.Branch("n_collided", &nColl, "n_collided/I");
  t.Branch("n_within_ref", &nWithin, "n_within_ref/I");
  t.Branch("n_left_box", &nLeft, "n_left_box/I");
  t.Branch("n_time_window", &nTw, "n_time_window/I");
  t.Branch("r_first_mean_um", &rMean, "r_first_mean_um/D");
  t.Branch("r_first_rms_um", &rRms, "r_first_rms_um/D");
  t.Branch("r_first_sem_um", &rSem, "r_first_sem_um/D");
  t.Branch("lambda_analytic_um", &lam, "lambda_analytic_um/D");
  t.Branch("z_first_mean_um", &zMean, "z_first_mean_um/D");
  t.Branch("t_first_mean_ns", &tMean, "t_first_mean_ns/D");
  t.Branch("e_first_mean_eV", &eFirst, "e_first_mean_eV/D");
  t.Branch("e_first_rms_eV", &eFirstRms, "e_first_rms_eV/D");
  t.Branch("e_after_mean_eV", &eAfter, "e_after_mean_eV/D");
  t.Branch("cos_theta_after_mean", &cosMean, "cos_theta_after_mean/D");
  t.Branch("chi_mean_deg", &chiMean, "chi_mean_deg/D");
  t.Branch("n_coll_mean", &ncMean, "n_coll_mean/D");
  t.Branch("box_half_um", &boxHalf, "box_half_um/D");
  t.Branch("time_window_ns", &tw, "time_window_ns/D");
  t.Branch("seconds", &secs, "seconds/D");
  for (const auto& s : sums) {
    point = s.index; e0 = s.energyEV; field = s.fieldKvcm;
    nPrim = static_cast<int>(s.nPrimaries); nColl = static_cast<int>(s.nCollided);
    nWithin = static_cast<int>(s.nWithinRef); nLeft = static_cast<int>(s.nLeftBox);
    nTw = static_cast<int>(s.nTimeWindow);
    rMean = s.rFirstMeanUm; rRms = s.rFirstRmsUm; rSem = s.rFirstSemUm;
    lam = s.lambdaAnalyticUm; zMean = s.zFirstMeanUm; tMean = s.tFirstMeanNs;
    eFirst = s.eFirstMean; eFirstRms = s.eFirstRms; eAfter = s.eAfterMean;
    cosMean = s.cosThetaAfterMean; chiMean = s.chiMeanDeg; ncMean = s.nCollMean;
    boxHalf = s.boxHalfUm; tw = s.timeWindowNs; secs = s.seconds;
    t.Fill();
  }
  t.Write("", TObject::kOverwrite);
}

json ConfigToJson(const Config& c) {
  return json{
      {"gas", {{"gas1", c.gas.gas1},
               {"gas1_fraction_pct", c.gas.frac1},
               {"gas2", c.gas.gas2},
               {"temperature_K", c.gas.temperatureK},
               {"pressure_Torr", c.gas.pressureTorr},
               {"enable_thermal_motion", c.gas.enableThermalMotion},
               {"enable_penning", c.gas.enablePenning},
               {"max_electron_energy_eV", c.gas.maxElectronEnergyEV}}},
      {"source", {{"initial_energies_eV", c.source.energiesEV},
                  {"emission", EmissionToString(c.source.emission)}}},
      {"scan", {{"field_kv_per_cm", c.scan.fieldsKvcm}}},
      {"volume", {{"box_half_size_um", c.volume.boxHalfSizeUm},
                  {"box_mfp_factor", c.volume.boxMfpFactor},
                  {"box_min_half_size_um", c.volume.boxMinHalfSizeUm}}},
      {"simulation", {{"n_primaries", c.simulation.nPrimaries},
                      {"collisions_per_electron", c.simulation.collisionsPerElectron},
                      {"time_window_ns", c.simulation.timeWindowNs},
                      {"time_window_safety", c.simulation.timeWindowSafety},
                      {"enable_rkn_steps", c.simulation.enableRknSteps},
                      {"random_seed", c.simulation.randomSeed},
                      {"max_collision_rows", c.simulation.maxCollisionRows}}},
      {"analysis", {{"reference_thickness_nm", c.analysis.referenceThicknessNm},
                    {"distance_hist_max_um", c.analysis.distanceHistMaxUm},
                    {"distance_hist_bins", c.analysis.distanceHistBins},
                    {"energy_hist_bins", c.analysis.energyHistBins},
                    {"angle_hist_bins", c.analysis.angleHistBins},
                    {"validate_mean_free_path", c.analysis.validateMeanFreePath},
                    {"validation_primaries", c.analysis.validationPrimaries},
                    {"validation_tolerance_pct", c.analysis.validationTolerancePct}}}};
}

std::string BuildRunFolderName(const Config& cfg) {
  const std::time_t now = std::time(nullptr);
  const std::tm tmLocal = *std::localtime(&now);
  std::ostringstream ss;
  ss << std::put_time(&tmLocal, "%y%m%d_%H-%M__")
     << cfg.source.energiesEV.size() << "E_x_" << cfg.scan.fieldsKvcm.size() << "F"
     << "__n" << cfg.simulation.nPrimaries;
  return ss.str();
}

std::string PointDirName(const int index, const double e0, const double field) {
  std::ostringstream ss;
  ss << "point_" << std::setfill('0') << std::setw(2) << index
     << "__E" << FileSafeNumber(e0) << "eV__F" << FileSafeNumber(field) << "kVcm";
  return ss.str();
}

}  // namespace

// ─── main ─────────────────────────────────────────────────────────────────────

int main(int argc, char* argv[]) {
  try {
    std::cout << std::unitbuf;  // stream the log to the GUI in real time

    gROOT->SetBatch(true);
    gStyle->SetOptStat(1110);
    TH1::AddDirectory(false);
    TH1::StatOverflows(true);

    const auto opts = ParseCli(argc, argv);
    const Config cfg = LoadConfig(opts.configPath);

    // AvalancheMicroscopic draws from Garfield's own engine, not ROOT's gRandom,
    // so both must be seeded for a reproducible run.  Random::SetEngine copies
    // the engine by value — seed it first.
    const auto seed = static_cast<UInt_t>(cfg.simulation.randomSeed);
    gRandom->SetSeed(seed);
    Garfield::RandomEngineRoot rngEngine;
    rngEngine.SetSeed(seed);
    Garfield::Random::SetEngine(rngEngine);

    const fs::path runDir =
        opts.outDir / (opts.runName.empty() ? BuildRunFolderName(cfg) : opts.runName);
    EnsureDirectory(runDir);

    std::cout << "Garfield++ gas study — first-collision kinematics\n"
              << "  config  : " << opts.configPath << "\n"
              << "  output  : " << runDir << "\n"
              << "  source  : " << cfg.source.energiesEV.size() << " launch energ"
              << (cfg.source.energiesEV.size() == 1 ? "y" : "ies") << " ["
              << FormatNumber(cfg.source.energiesEV.front()) << " .. "
              << FormatNumber(cfg.source.energiesEV.back()) << "] eV, "
              << EmissionToString(cfg.source.emission) << " emission\n"
              << "  fields  : " << cfg.scan.fieldsKvcm.size() << " point(s) ["
              << FormatNumber(cfg.scan.fieldsKvcm.front()) << " .. "
              << FormatNumber(cfg.scan.fieldsKvcm.back()) << "] kV/cm\n"
              << "  stats   : " << cfg.simulation.nPrimaries << " primaries per point, "
              << cfg.simulation.collisionsPerElectron << " collision(s) recorded each\n"
              << "  ref.    : " << FormatNumber(cfg.analysis.referenceThicknessNm)
              << " nm reference thickness\n";

    std::cout << "\nSetting up gas (no gas table needed — microscopic tracking only)...\n";
    MediumMagboltz gas(cfg.gas.gas1, cfg.gas.frac1, cfg.gas.gas2, 100. - cfg.gas.frac1);
    SetupGas(gas, cfg.gas);

    if (opts.dumpCrossSections) {
      DumpCrossSections(gas, runDir / "cross_sections.csv", cfg.gas.maxElectronEnergyEV);
      WriteJsonFile(runDir / "run_config.json", ConfigToJson(cfg));
      return 0;
    }

    std::cout << "\n  Mean free path at the launch energies (zero field, fixed energy):\n";
    for (const double e : cfg.source.energiesEV) {
      std::cout << "    " << std::setw(6) << FormatNumber(e, 2) << " eV -> "
                << FormatNumber(MeanFreePathCm(gas, e) * kCmToUm, 4) << " um  ("
                << FormatNumber(gas.GetElectronCollisionRate(e, 0), 3) << " collisions/ns)\n";
    }

    std::vector<ValidationResult> validation;
    if (cfg.analysis.validateMeanFreePath) {
      std::cout << "\n  Zero-field validation ("
                << cfg.analysis.validationPrimaries
                << " primaries per energy) — <r_first> must reproduce lambda:\n";
      validation = ValidateMeanFreePath(gas, cfg);
    }

    // One set of histogram axes for the whole run — see HistRanges.
    HistRanges ranges;
    {
      double lambdaMaxUm = 0., eMax = 0., tMax = 0.;
      for (const double e : cfg.source.energiesEV) {
        const double lamUm = MeanFreePathCm(gas, e) * kCmToUm;
        lambdaMaxUm = std::max(lambdaMaxUm, lamUm);
        tMax = std::max(tMax, 10. / gas.GetElectronCollisionRate(e, 0));
        for (const double f : cfg.scan.fieldsKvcm) {
          // Worst case energy at the first collision: the launch energy plus what
          // the field can add over a couple of mean free paths.
          eMax = std::max(eMax, std::max(4. * e, e + f * 1.e3 * lamUm * kUmToCm * 2.));
        }
      }
      ranges.rMaxUm = cfg.analysis.distanceHistMaxUm > 0.
                          ? cfg.analysis.distanceHistMaxUm
                          : 5. * lambdaMaxUm;
      ranges.rMaxNm = 10. * cfg.analysis.referenceThicknessNm;
      ranges.eMax = std::min(eMax, cfg.gas.maxElectronEnergyEV);
      ranges.tMax = tMax;
      std::cout << "\n  Histogram axes (shared by every scan point so the curves "
                   "overlay directly):\n"
                << "    distance 0 .. " << FormatNumber(ranges.rMaxUm, 3) << " um"
                << "   (zoomed 0 .. " << FormatNumber(ranges.rMaxNm, 1) << " nm)\n"
                << "    energy   0 .. " << FormatNumber(ranges.eMax, 3) << " eV\n"
                << "    time     0 .. " << FormatNumber(ranges.tMax, 6) << " ns\n";
    }

    const fs::path rootPath = runDir / "gas_study.root";
    auto file = std::make_unique<TFile>(rootPath.c_str(), "RECREATE");
    if (!file || file->IsZombie())
      throw std::runtime_error("Could not open " + rootPath.string() + " for writing.");

    TreeBuffers buf;
    file->cd();
    auto* collTree = new TTree("collisions", "one entry per recorded collision");
    auto* primTree = new TTree("primaries", "one entry per launched electron");
    BookCollisionTree(collTree, buf);
    BookPrimaryTree(primTree, buf);

    std::vector<PointSummary> sums;
    std::size_t collisionRows = 0;
    int index = 0;
    const std::size_t nPoints = cfg.source.energiesEV.size() * cfg.scan.fieldsKvcm.size();

    for (const double e0 : cfg.source.energiesEV) {
      for (const double f : cfg.scan.fieldsKvcm) {
        const std::string dirName = PointDirName(index, e0, f);
        std::cout << "\n[" << (index + 1) << "/" << nPoints << "] E0 = "
                  << FormatNumber(e0, 2) << " eV, E-field = " << FormatNumber(f, 3)
                  << " kV/cm\n";
        auto* pointDir = file->mkdir(dirName.c_str());
        auto s = RunScanPoint(gas, cfg, index, e0, f, ranges, pointDir, collTree,
                              primTree, buf, collisionRows);
        s.dirName = dirName;
        std::cout << "    -> first collision at "
                  << FormatNumber(s.rFirstMeanUm, 4) << " +/- "
                  << FormatNumber(s.rFirstSemUm, 4) << " um (lambda(E0) = "
                  << FormatNumber(s.lambdaAnalyticUm, 4) << " um), energy "
                  << FormatNumber(s.eFirstMean, 4) << " eV, "
                  << FormatNumber(100. * static_cast<double>(s.nWithinRef) /
                                  static_cast<double>(s.nPrimaries), 3)
                  << "% within " << FormatNumber(cfg.analysis.referenceThicknessNm)
                  << " nm  [" << FormatNumber(s.seconds, 1) << " s]\n";
        sums.push_back(std::move(s));
        ++index;
      }
    }

    file->cd();
    collTree->Write("", TObject::kOverwrite);
    primTree->Write("", TObject::kOverwrite);
    WriteSummaryTree(file.get(), sums);
    file->Close();
    std::cout << "\n  ROOT output written to: " << rootPath << "\n";

    WriteSummaryCsv(runDir / "summary.csv", sums, cfg);
    WriteJsonFile(runDir / "run_config.json", ConfigToJson(cfg));

    // ── self-checks ──
    std::size_t totalLeftBox = 0, totalTimeWindow = 0, notCollided = 0;
    for (const auto& s2 : sums) {
      totalLeftBox += s2.nLeftBox;
      totalTimeWindow += s2.nTimeWindow;
      notCollided += s2.nPrimaries - s2.nCollided;
    }
    bool validationOk = true;
    for (const auto& v : validation) validationOk = validationOk && v.ok;

    std::cout << "\nSelf-checks\n";
    if (validation.empty()) {
      std::cout << "  mean free path       : not validated (analysis.validate_mean_free_path = false)\n";
    } else {
      double worst = 0., worstTol = 0.;
      for (const auto& v : validation) {
        if (std::abs(v.deviationPct) > worst) {
          worst = std::abs(v.deviationPct);
          worstTol = v.tolerancePct;
        }
      }
      std::cout << "  mean free path       : " << (validationOk ? "OK" : "FAIL")
                << "  (worst zero-field deviation " << FormatNumber(worst, 2)
                << " %, tolerance +/-" << FormatNumber(worstTol, 2) << " %)\n";
    }
    std::cout << "  never collided       : " << notCollided << "\n"
              << "  left the box         : " << totalLeftBox << "\n"
              << "  cut by time window   : " << totalTimeWindow
              << "  (bounds the collision count only — the first collision is unaffected)\n";

    // How far the field pulls the first collision in.  This is physics, not a
    // check: the electron gains energy during its free flight, the cross section
    // grows with energy over this range, and so it collides sooner than a
    // fixed-energy electron would.  Printed as a ratio so the trend is visible.
    std::cout << "\n  Field pull-in — <r_first> / lambda(E0), and the energy at the first collision:\n";
    for (const auto& s2 : sums) {
      if (s2.nCollided == 0) continue;
      std::cout << "    E0 = " << std::setw(6) << FormatNumber(s2.energyEV, 2)
                << " eV @ " << std::setw(7) << FormatNumber(s2.fieldKvcm, 3)
                << " kV/cm:  ratio " << FormatNumber(s2.rFirstMeanUm / s2.lambdaAnalyticUm, 3)
                << "   <E_first> = " << FormatNumber(s2.eFirstMean, 3) << " eV"
                << "   within " << FormatNumber(cfg.analysis.referenceThicknessNm, 0) << " nm: "
                << FormatNumber(100. * static_cast<double>(s2.nWithinRef) /
                                static_cast<double>(s2.nPrimaries), 3) << " %\n";
    }

    if (!validationOk)
      std::cout << "\n  WARNING: the zero-field mean free path check failed. The measured\n"
                   "           first-collision distance does not reproduce v(E0)/rate(E0).\n";
    if (notCollided > 0 || totalLeftBox > 0)
      std::cout << "\n  WARNING: " << (notCollided + totalLeftBox)
                << " electron(s) left the tracking box before colliding —\n"
                   "           raise volume.box_mfp_factor.\n";

    std::cout << "\nDone.\n";
    return (validationOk && notCollided == 0 && totalLeftBox == 0) ? 0 : 2;
  } catch (const std::exception& e) {
    std::cerr << "\nError: " << e.what() << "\n";
    return 1;
  }
}
