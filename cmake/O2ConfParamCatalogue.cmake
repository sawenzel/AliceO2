# Copyright 2019-2020 CERN and copyright holders of ALICE O2.
# See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
# All rights not expressly granted are reserved.
#
# This software is distributed under the terms of the GNU General Public
# License v3 (GPL Version 3), copied verbatim in the file "COPYING".
#
# In applying this license CERN does not waive the privileges and immunities
# granted to it by virtue of its status as an Intergovernmental Organization
# or submit itself to any jurisdiction.

include_guard()

# Writes share/config/configurable-params.json at install time, after all
# libraries are installed. A failure only warns, it never fails the install.
function(o2_install_conf_param_catalogue)
  install(CODE "
    set(prefix \"\$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}\")
    set(libdir \"\${prefix}/${CMAKE_INSTALL_LIBDIR}\")
    set(catalogue \"\${prefix}/share/config/configurable-params.json\")
    file(MAKE_DIRECTORY \"\${prefix}/share/config\")
    execute_process(COMMAND \${CMAKE_COMMAND} -E env
                            \"LD_LIBRARY_PATH=\${libdir}:\$ENV{LD_LIBRARY_PATH}\"
                            \"DYLD_LIBRARY_PATH=\${libdir}:\$ENV{DYLD_LIBRARY_PATH}\"
                            \"ROOT_INCLUDE_PATH=\${prefix}/include:\$ENV{ROOT_INCLUDE_PATH}\"
                            \"\${prefix}/bin/o2-conf-param-dump\" --libdir \"\${libdir}\" -o \"\${catalogue}\"
                    RESULT_VARIABLE rc
                    OUTPUT_VARIABLE out
                    ERROR_VARIABLE err)
    if(rc EQUAL 0)
      message(STATUS \"Installing: \${catalogue}\")
    else()
      message(WARNING \"Could not write \${catalogue} (rc=\${rc}):\\n\${err}\")
    endif()
  ")
endfunction()
