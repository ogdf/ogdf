[OGDF](../../README.md) » [Developer's Guide](../dev-guide.md) » [Porting Guide](../porting.md) » Unreleased

# Porting from Foxglove to current unreleased version

## Build configuration

### OGDF_ARCH

The CMake option `OGDF_ARCH` is now empty by default (instead of `native`).
Hence, OGDF is no longer compiled with `-march=native` unless you ask for it,
and the resulting binaries can be used on CPUs other than the one of the build machine.

As a consequence, instruction set extensions that are not part of the default
target of your compiler are not used anymore.
On x86-64, this usually includes SSE3, such that `SpringEmbedderFRExact` uses its
implementation without SSE3 intrinsics. It may be slower and compute slightly different layouts.
To restore the previous behavior, pass `-DOGDF_ARCH=native` to CMake.

Existing build directories keep the cached value `native` until you change it
(e.g., via `cmake -DOGDF_ARCH= .`) or delete the CMake cache.
