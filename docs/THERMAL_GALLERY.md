# Toxal Thermal gallery

Actual Qt desktop captures from the Linux Release build at
[`088cdf1`](https://github.com/3more102/toxal/commit/088cdf19bce7cdff64a994a61ce156e3071abc85), using the native runner.
These are offscreen captures of the app and solver, not mockups or evidence
of a first-user desktop trial. Select a capture for full size.

| Study | What the capture shows |
| --- | --- |
| [Convecting wall](assets/readme/wall.webp) | Native box project with mixed boundaries; 108 nodes, 288 tetrahedra; 362.5 K at the selected centerline x-location; 75 W convective power. |
| [Internally heated cube](assets/readme/heated-cube.webp) | Volumetric heat source; center probe 301.67643 K; exterior 300 K. |
| [Anisotropic wall](assets/readme/material-tensor.webp) | Six conductivity tensor components alongside the native solution slice. |
| [Imported Gmsh study](assets/readme/gmsh-study.webp) | Separate tagged-mesh study; 12 tetrahedra, temperatures from 300 to 400 K, result probe and enabled VTK/study export. |

## Imported mesh

[![Toxal's imported Gmsh study dialog showing boundary tags, a 300 K node probe, and export controls.](assets/readme/gmsh-study.webp)](assets/readme/gmsh-study.webp)

[Repeat the box studies and imported-mesh example](THERMAL_DESKTOP.md) · [Return to the README](../README.md)
