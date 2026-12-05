// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file   testCcdbApiHeadersSnapshot.cxx
/// \brief  Tests without a server: retrieveHeaders serves a local snapshot and does not cache a failed call; a redirect keeps the validity of the entry at the path

#define BOOST_TEST_MODULE CCDB
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK

#include "CCDB/CcdbApi.h"
#include "CCDB/CCDBDownloader.h"
#include <boost/test/unit_test.hpp>
#include <fmt/format.h>
#include <TFile.h>
#include <TObjString.h>
#include <cstdlib>
#include <filesystem>
#include <map>
#include <string>
#include <unistd.h>

namespace fs = std::filesystem;
using Headers = std::map<std::string, std::string>;

namespace
{
// a port nobody listens on, so every call fails at once
const std::string sUnreachable = "http://127.0.0.1:1";
const long sTimestamp = 1000;

// a fresh cache directory, used as ALICEO2_CCDB_LOCALCACHE
std::string makeCache(std::string const& name)
{
  auto dir = fs::temp_directory_path() / fmt::format("ccdbheaders-{}-{}", getpid(), name);
  fs::create_directories(dir);
  setenv("ALICEO2_CCDB_LOCALCACHE", dir.c_str(), 1);
  return dir.string();
}

void writeSnapshot(std::string const& cache, std::string const& path, Headers const& meta)
{
  fs::create_directories(cache + "/" + path);
  TFile f((cache + "/" + path + "/snapshot.root").c_str(), "RECREATE");
  TObjString obj("payload");
  f.WriteObjectAny(&obj, TObjString::Class(), "ccdb_object");
  f.WriteObjectAny(&meta, TClass::GetClass(typeid(meta)), o2::ccdb::CcdbApi::CCDBMETA_ENTRY);
}
} // namespace

BOOST_AUTO_TEST_CASE(headers_served_from_snapshot)
{
  auto cache = makeCache("snapshot");
  const std::string path = "Test/Headers/Redirect";
  const Headers stored{{"Valid-From", "7"}, {"Valid-Until", "8"}, {"ETag", "\"abc\""}, {"Created", "5"}};
  writeSnapshot(cache, path, stored);

  o2::ccdb::CcdbApi api;
  api.init(sUnreachable);
  auto headers = api.retrieveHeaders(path, {}, sTimestamp);
  BOOST_CHECK(headers == stored);
  BOOST_CHECK(!fs::exists(cache + "/" + path + "/" + std::to_string(sTimestamp)));
  unsetenv("ALICEO2_CCDB_LOCALCACHE");
}

BOOST_AUTO_TEST_CASE(failed_call_not_cached)
{
  auto cache = makeCache("failed");
  const std::string path = "Test/Headers/Absent";

  o2::ccdb::CcdbApi api;
  api.init(sUnreachable);
  auto headers = api.retrieveHeaders(path, {}, sTimestamp);
  BOOST_CHECK(headers.empty());
  BOOST_CHECK(!fs::exists(cache + "/" + path + "/" + std::to_string(sTimestamp) + "/header.json"));
  unsetenv("ALICEO2_CCDB_LOCALCACHE");
}

BOOST_AUTO_TEST_CASE(redirect_keeps_entry_validity)
{
  // the entry at the path, a redirect to another entry, then the file download of that entry
  Headers headers;
  o2::ccdb::addTransferHeaders(headers, {{"Valid-From", "100"}, {"Valid-Until", "200"}, {"Created", "150"}, {"Redirect", "/Other/7/uuid"}, {"Content-Length", "0"}});
  o2::ccdb::addTransferHeaders(headers, {{"Valid-From", "7"}, {"Valid-Until", "8"}, {"Created", "5"}, {"Content-Length", "0"}});
  o2::ccdb::addTransferHeaders(headers, {{"Valid-From", "7"}, {"Valid-Until", "8"}, {"Created", "5"}, {"Content-Length", "1000"}, {"ObjectType", "T"}});
  BOOST_CHECK_EQUAL(headers["Valid-From"], "100");
  BOOST_CHECK_EQUAL(headers["Valid-Until"], "200");
  BOOST_CHECK_EQUAL(headers["Created"], "150");
  BOOST_CHECK_EQUAL(headers["Redirect-Valid-From"], "7");
  BOOST_CHECK_EQUAL(headers["Redirect-Valid-Until"], "8");
  BOOST_CHECK_EQUAL(headers["Redirect-Created"], "5");
  BOOST_CHECK_EQUAL(headers["Content-Length"], "1000");
  BOOST_CHECK_EQUAL(headers["ObjectType"], "T");
}

BOOST_AUTO_TEST_CASE(plain_entry_unchanged)
{
  // the entry, then its file download carrying the same validity
  Headers headers;
  o2::ccdb::addTransferHeaders(headers, {{"Valid-From", "100"}, {"Valid-Until", "200"}, {"Created", "150"}, {"Content-Length", "0"}});
  o2::ccdb::addTransferHeaders(headers, {{"Valid-From", "100"}, {"Valid-Until", "200"}, {"Created", "150"}, {"Content-Length", "1000"}});
  const Headers expected{{"Valid-From", "100"}, {"Valid-Until", "200"}, {"Created", "150"}, {"Content-Length", "1000"}};
  BOOST_CHECK(headers == expected);
}
