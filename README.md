# NuGA.NET

## Vector-valued signals

`QuadraticSpaces/Signals` holds batched polar scale-rotations, the vector-valued (VV) convolution of Dalal and Sandoval (direct, or by FFT) and planar Fourier transforms.
It ports NuGApy's `nuga.signals`; see the "signals API" section of `QuadraticSpaces/NuGA_API_Guide.adoc`.
To validate it, run `VectorSignalsEuclideanValidations.ValidateAll("<NuGA-Rust>/fixtures/signals.json")`, which replays the NuGApy fixtures.
