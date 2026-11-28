#!/usr/bin/env bash
# Source this before running TELEMAC on Linux:  source telemac_env.sh
# (On Windows the openTELEMAC installer creates an equivalent shortcut/batch file.)
export HOMETEL=${HOMETEL:-/opt/telemac/v9.1.2}
export BUILD_DIR=${BUILD_DIR:-$HOMETEL/builds/HEAD_gfortran_release}
export PATH=$HOMETEL/scripts/python3:$BUILD_DIR/bin:$PATH
export PYTHONPATH=$HOMETEL/scripts/python3
export PYTHONUNBUFFERED=1
# Cloud/Docker containers run as root and OpenMPI refuses that by default.
# Not needed on a normal laptop account.
if [ "$(id -u)" = "0" ]; then
  export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
fi
# TelApy (TELEMAC Python API, built with: build_telemac.py -m telapy ...)
export PYTHONPATH=$BUILD_DIR/lib:$PYTHONPATH
