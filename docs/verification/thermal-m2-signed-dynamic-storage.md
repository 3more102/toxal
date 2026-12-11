# Signed source during adaptive cooling with evolving heat capacity

This independent manufactured case exercises the same stored-energy formulation
on a different physical trajectory: the temperature decreases everywhere while
stored energy first rises and then falls. It adds a numerical witness without
changing the solver.

## Reference

On the insulated \(1\times0.5\times0.25\) m box, conductivity is 0.001,
\(C(x,s)=(1+2x)(1+s/4)\), and the manufactured temperature is
\(T(s)=8-s/2\). The source derived from \(\partial_s(CT)\) is
\((1+2x)(1.5-s/4)\); it reverses sign at physical time 6 s, within the
second macro step. Absolute temperatures remain positive. The integral of
\(1+2x\) is 0.25; exact heat contents at 0/5/10/15 s are
2, 3.09375, 2.625 and 0.59375 J. Signed input energy at each macro step is
+1.09375, −0.46875 and −2.03125 J, respectively; wall energies are zero.

## Reproduce

~~~
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --target toxal_core
c++ -DNDEBUG -O3 -std=c++20 -Iinclude \
  verification/experiments/verify_adaptive_signed_dynamic_storage_3d.cpp \
  build/libtoxal_core.a -o signed-storage-clock
for n in 32 48; do
  for clock in ordinary rounded; do
    (ulimit -v 1048576; taskset -c 8 ./signed-storage-clock "$n" "$clock") > "$n-$clock.csv"
  done
done
(ulimit -v 1048576; taskset -c 8 ./signed-storage-clock 48 rounded) > repeat.csv
cmp 48-rounded.csv repeat.csv
~~~

Choose an available CPU if CPU 8 is unavailable. Rounded absolute time is
\(2^{52}\) s; the physical interval remains 15 s. Every case ran three
accepted Crank–Nicolson macro steps and six substep solves. Each published
nodal field, source integral, capacity-weighted storage, boundary contribution,
and energy residual is checked against the independent values above.

## Measured evidence

Linux / GCC 14.2 Release, Intel Xeon Platinum 8573C, pinned CPU 8,
1,048,576 KiB virtual limit. Independent builds occupied other cores at
the time, so timings below are resource observations, not a speed comparison.
Both 196,608 and 663,552 tetrahedra passed for ordinary and rounded clocks.
Across four cases the worst nodal deviation was 1.04939e-10 K and worst
absolute energy closure 2.44250e-14 J. The 663,552-cell rounded case had
117,649 free nodes and 302,452 KiB peak RSS (302,476 KiB on repeat);
13.059 / 13.042 s solver wall time. The rounded repeat stdout was byte
identical, SHA-256
b71d61dad02da4a8dc24f99f69fc73af61b27de0883f32dc8f3f930cb8e757bf.
Raw deterministic frame output: [thermal-m2-signed-dynamic-storage.csv](thermal-m2-signed-dynamic-storage.csv).

This is not a soak/endurance run, a Windows verification, or a competitor result.
