# Installed Toxal parallel CSR consumer verification
Independent downstream CMake consumer, no explicit Threads discovery, no
source-tree include/link paths and no manual compiler flags. Checks installed
TOXAL::Core declares Threads::Threads transitively, config resolves it, and
C++20 feature inheritance compiles a public parallel CSR consumer.
Synthetic exact-integer sparse matrix, two calls per worker configuration
1,2,4,8,16,32; compares every result to integer arithmetic, canonical serial
bit pattern and repeated parallel bit pattern, checks deterministic complete
partitioning. Small/empty, invalid worker and non-nearest rounding controls.
CPU only, no GPU or physical benchmark.

Result: authorized final integrated producer CMake build was installed into
an independent prefix, then that prefix was renamed before downstream
configuration. CMake 4.5.2/GNU C++ verified installed Threads dependency,
relocated SDK include path and archive, inherited C++20 mode, 1/1 CTest
passed, direct repeat passed. Linux libc pthread probe succeeded; no explicit
consumer -pthread flag was necessary or supplied on this platform. Actual
parallel workers 1,2,4,8,16,32 each; 98,304 row comparisons per invocation,
196,608 across installed CTest and repeat (each row checks exact integer,
serial bit pattern and repeated parallel bit pattern). Direct-link fixture
smoke is separate and not counted in this installed proof. CPU only, no
cross-platform, GPU, hardware or universal performance claims. Producer
source/build were not modified.
