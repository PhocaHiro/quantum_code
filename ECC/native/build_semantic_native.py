#!/usr/bin/env python3
from pathlib import Path
import subprocess
import sysconfig

here=Path(__file__).resolve().parent.parent
include=here/".build-deps/pybind11/include"
if not include.exists():raise SystemExit("Install pybind11 into .build-deps first")
subprocess.run(["c++","-std=c++20","-O3","-shared","-undefined","dynamic_lookup","-fPIC",
    "-I"+str(include),"-I"+sysconfig.get_path("include"),str(here/"native/semantic_native.cpp"),
    "-o",str(here/("_semantic_native"+sysconfig.get_config_var("EXT_SUFFIX")))],check=True)
print("Built semantic native expander")
