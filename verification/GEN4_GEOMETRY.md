# Tetrahedral invariance study

From the repo root on Linux x86-64 with GCC 14.2 and Python 3.12:

```sh
g++ -O2 -std=c++20 -Iinclude src/fem/mesh3d.cpp verification/gen4_quality.cpp -o quality
python3 verification/gen4_geometry.py ./quality measured.csv
gzip -dc verification/geometry.csv.gz | cmp - measured.csv
```

The exact-coordinate oracle uses rational outward normals and scale-normalized trigonometry. One reference per shape and transform is reused across all 24 permutations. All 23,040 rows met a relative tolerance of 1e-10 for volume, mean ratio and minimum angle, with a maximum below 5e-16 on this host. The second execution reproduced the CSV byte for byte. Other platforms should use the tolerance gate.

Three power-of-two scales, eight heights, five shears, four axis orientations and two translations produce 960 input tuples. These structured cases exclude arbitrary oblique rotations and degenerate meshes. The original 4,608 pilot cases are included in this count.

Run python3 plot_gen4.py inside verification with Matplotlib to regenerate the FEM and GMRES comparison.
