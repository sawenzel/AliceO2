// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

// Writes a JSON catalogue of all ConfigurableParam keys found in the O2 libraries

#include "CommonUtils/ConfigurableParam.h"
#include "CommonUtils/StaticTLSReserve.h"
#include "O2Version.h"
#include <boost/program_options.hpp>
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>
#include <dlfcn.h>
#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <regex>
#include <string>
#include <vector>

namespace bpo = boost::program_options;
namespace bpt = boost::property_tree;
namespace fs = std::filesystem;

int main(int argc, char* argv[])
{
  // Geant4 libraries loaded by dlopen need a static TLS reserve
  o2::ensureStaticTLSReserve(argv);
  bpo::options_description options("Writes a JSON catalogue of all ConfigurableParam keys of the O2 libraries");
  options.add_options()                                                                                                                     //
    ("help,h", "show this help")                                                                                                            //
    ("libdir", bpo::value<std::string>()->default_value(""), "directory with the libraries to load (default: $O2_ROOT/lib)")                //
    ("include", bpo::value<std::string>()->default_value("^libO2.*\\.(so|dylib)$"), "regex for the library file names to load")             //
    ("exclude", bpo::value<std::string>()->default_value("CUDA|HIP|OCL"), "regex for library file names not to load (GPU device backends)") //
    ("no-load", "do not load any library; catalogue only the parameters already linked in")                                                 //
    ("output,o", bpo::value<std::string>()->default_value("-"), "output file ('-' for stdout)");

  bpo::variables_map vm;
  try {
    bpo::store(bpo::parse_command_line(argc, argv, options), vm);
    bpo::notify(vm);
  } catch (const bpo::error& e) {
    std::cerr << e.what() << "\n"
              << options << "\n";
    return 1;
  }
  if (vm.count("help")) {
    std::cout << options << "\n";
    return 0;
  }

  bpt::ptree libraries;
  bpt::ptree failed;
  int nloaded = 0;
  if (!vm.count("no-load")) {
    auto libdir = vm["libdir"].as<std::string>();
    if (libdir.empty()) {
      const char* o2root = std::getenv("O2_ROOT");
      if (!o2root) {
        std::cerr << "O2_ROOT is not set; give --libdir\n";
        return 1;
      }
      libdir = std::string(o2root) + "/lib";
    }
    const std::regex include(vm["include"].as<std::string>());
    const std::regex exclude(vm["exclude"].as<std::string>());
    std::vector<fs::path> libs;
    for (auto const& entry : fs::directory_iterator(libdir)) {
      const auto name = entry.path().filename().string();
      const bool excluded = !vm["exclude"].as<std::string>().empty() && std::regex_search(name, exclude);
      if (std::regex_search(name, include) && !excluded) {
        libs.push_back(entry.path());
      }
    }
    std::sort(libs.begin(), libs.end());
    // each library registers its parameters with static initialisers when loaded
    for (auto const& lib : libs) {
      if (dlopen(lib.c_str(), RTLD_NOW | RTLD_GLOBAL)) {
        ++nloaded;
      } else {
        const char* err = dlerror();
        bpt::ptree item;
        item.put("library", lib.filename().string());
        item.put("error", err ? err : "unknown");
        failed.push_back({"", item});
        std::cerr << "could not load " << lib.filename().string() << ": " << (err ? err : "unknown") << "\n";
      }
    }
  }
  libraries.put("loaded", nloaded);
  libraries.add_child("failed", failed);

  bpt::ptree registered;
  o2::conf::ConfigurableParam::fillCatalogue(registered);
  registered.sort();

  // a main key registered by more than one class is kept once and listed as a conflict
  bpt::ptree params;
  bpt::ptree conflicts;
  for (auto const& [key, entry] : registered) {
    if (registered.count(key) == 1) {
      params.push_back({key, entry});
      continue;
    }
    if (params.find(key) != params.not_found()) {
      continue;
    }
    bpt::ptree classes;
    auto range = registered.equal_range(key);
    for (auto it = range.first; it != range.second; ++it) {
      bpt::ptree item;
      item.put_value(it->second.get<std::string>("class"));
      classes.push_back({"", item});
    }
    auto merged = entry;
    merged.add_child("conflicting_classes", classes);
    params.push_back({key, merged});
    bpt::ptree item;
    item.put_value(key);
    conflicts.push_back({"", item});
    std::cerr << "main key " << key << " is registered by " << classes.size() << " classes\n";
  }

  bpt::ptree catalogue;
  catalogue.put("schema_version", 1);
  catalogue.put("o2_version", o2::fullVersion());
  catalogue.put("git_revision", o2::gitRevision());
  catalogue.add_child("libraries", libraries);
  catalogue.add_child("conflicts", conflicts);
  catalogue.add_child("params", params);

  const auto output = vm["output"].as<std::string>();
  if (output == "-") {
    bpt::write_json(std::cout, catalogue);
  } else {
    std::ofstream out(output);
    if (!out) {
      std::cerr << "cannot write " << output << "\n";
      return 1;
    }
    bpt::write_json(out, catalogue);
  }
  std::cerr << "catalogued " << params.size() << " parameters from " << nloaded << " libraries, " << failed.size() << " failed to load\n";
  return 0;
}
