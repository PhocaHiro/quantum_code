#!/usr/bin/env python3
"""Build the small netlist expander; the simulation engine is official kickmix."""
from pathlib import Path
import subprocess
import sysconfig

here=Path(__file__).resolve().parent
root=here.parents[1]
includes=list((root/".build-deps").glob("pybind11/include/pybind11/pybind11.h"))
includes+=list(Path("/private/tmp/ecc-uv-cache").glob("archive-v0/*/pybind11/include/pybind11/pybind11.h"))
if not includes:
    raise SystemExit("Install pybind11 into ECC/.build-deps first")
cmd=["c++","-std=c++20","-O3","-shared","-undefined","dynamic_lookup","-fPIC",
     "-I"+str(includes[0].parents[1]),"-I"+sysconfig.get_path("include"),
     str(here/"kickmix_native.cpp"),"-o",str(here/("_kickmix_native"+sysconfig.get_config_var("EXT_SUFFIX")))]
subprocess.run(cmd,check=True)
print("Built native expander")
