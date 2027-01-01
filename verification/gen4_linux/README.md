# Linux integrated regression

Tested code at 76ecb3dd0791ddcacf8d57ee7c078c5fd5f31fb3. The C++ build used its solver parent a193c73, with identical src, include, tests and CMake configuration. The integrated commit added verification data and scripts. GCC 14.2, -O1, CMake 4.5.2, x86-64 Linux, Python 3.12, Qt offscreen with PySide6 6.12.1. The Gmsh launcher reported 4.13.1.

The first unit run failed six checkpoint file tests because /tmp was absent. With TMPDIR set to a writable workspace folder the combined run passed 240 of 240 CTest entries. This includes the executable with 1,167 unit cases. The separate installed package consumer passed seven checks after relocation. Five desktop scripts passed 170 test invocations, including process failure controls. Do not sum the nested counts.

The 24 installed thermal cases met 192 error bounds. MSH2 and MSH4.1 produced identical VTK bytes. The GTK or Windows native display and physical hardware were outside this run.

Run `bash verification/gen4_linux/replay.sh` from the repository root with the installed desktop Python package and Gmsh on PATH. The helper collects the individually executed steps. It was syntax checked separately.

![Offscreen Qt capture of the verified 75 W solve](desktop.png)
