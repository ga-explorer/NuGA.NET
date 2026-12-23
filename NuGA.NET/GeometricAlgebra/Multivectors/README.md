# Float64 multivectors

## Types

```
XGaFloat64Multivector (abstract, immutable)
├── XGaFloat64KVector (abstract: all terms of one grade)
│   ├── XGaFloat64Scalar          grade 0
│   ├── XGaFloat64Vector          grade 1
│   ├── XGaFloat64Bivector        grade 2
│   └── XGaFloat64HigherKVector   grade ≥ 3
├── XGaFloat64GradedMultivector   one k-vector per grade (default for mixed results)
└── XGaFloat64UniformMultivector  a single id → scalar dictionary (reference representation)
```

All types are partial classes; each operation family lives in its own file:

| File | Operations |
| --- | --- |
| `ProductGp.cs`, `ProductOp.cs`, `ProductLcp.cs`, `ProductRcp.cs`, `ProductSp.cs`, `ProductFdp.cs`, `ProductHip.cs`, `ProductCp.cs`, `ProductAcp.cs` | The bilinear products and their Euclidean (`E`) variants, for every pair of operand types, plus the composer methods (`AddGpTerms`, ...) that implement them. |
| `*UnaryBinaryOps.cs` | Addition, scaling, involutions, norms, inverses, duals, part extraction, exponentials. |
| `XGaFloat64MultivectorUnaryBinaryOps.cs` | Power series (`Exp`, `Sin`, `Cos`, `Sinh`, `Cosh` by Taylor series with scaling-and-squaring and a relative stopping test). |
| `NumericalGaOps.cs` | Bivector ↔ skew-symmetric matrix conversions, tridiagonality tests and closed-form blade exponentials (`BladeExp`). |
| `LinearMapOps.cs`, `SubspaceOps.cs` | Product matrices, rotor construction from vectors, projections and reflections. |
| `ConvertOps.cs` | Conversions to arrays, matrices and other vector types. |
| `XGaFloat64DenseGeometricProduct.cs` | Geometric product accumulated in an array, for many terms and at most 12 basis vectors. |
| `*Composer.cs` | Mutable builders that accumulate terms (all products end up here). |
| `XGaFloat64RandomComposer.cs` | Random multivectors for tests and benchmarks. |
| `XGaFloat64SimpleBivector.cs` | Bivectors known to be blades (closed-form exponentials). |

## How a product is computed

`a.Gp(b)` creates a composer from the processor and calls `AddGpTerms(a, b)`. For each pair of
stored terms (id₁, x₁), (id₂, x₂) it calls `Metric.GpSignAndId(id₁, id₂, out id)` and adds
`±x₁x₂` to the term `id`. The other products filter pairs by a grade rule before doing the same.
The composer returns the most specific multivector type for the collected terms.

## Numerical notes

* No near-zero pruning is done on results; cancellations may leave terms of size ~1e-16. Use
  `IsNearZero(tolerance)` or `GetPart(...)` when exact zero tests matter.
* `IsZero` means *no stored terms*; it is exact.
* `Exp`, `Sin`, ... handle nilpotent arguments (e.g. null bivectors in degenerate metrics) because
  the series stopping test is relative to the accumulated sum.
