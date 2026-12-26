# SymmetryOperators — symmetry-indexed operator theory for vector-valued signals

This folder implements Parts III and IV of *Symmetry-Indexed Operator Theory for Vector-Valued Signals* (v6).
The theorem numbers of v6 are those of v5. v5 keeps Parts I–III of v4 (same section and theorem numbers) with one correction, the spin-lift period
in Theorem 7, and adds Part IV (§17–23), which takes the five problems v4 left open. "What changed in v5" below lists
the code that changed. "Filters, covariances and margins" has the parts that go beyond the paper.
Every type's XML comment names the definition or theorem it implements, so you can start at any class and find
the paper text it comes from, or start at a theorem below and find its code and its test.

## The one idea

> Choose a symmetry group **G**. The operator class is everything real-linear that commutes with G (the
> commutant 𝒜(G)). The transform is the decomposition of the signal space into G's irreducible pieces. The
> transfer object is the operator restricted to each piece. The distance to the class is measured by group
> averaging. (Executive summary; Axiom of §6.)

The code follows that chain: `Signals` → `Symmetry` → `Operators` → `Transforms` → `Polarization` → `Ladder`.
Part IV adds `TimeFrequency` (§20), `Nonlinear` (§21) and `Passivity` (§22), which build on the same namespaces.

## How this reads as Algebraic Signal Processing (Püschel–Moura)

| ASP concept | Classical DFT model | Here | Code |
| --- | --- | --- | --- |
| Signal module ℳ, coordinate map Φ | ℂ[x]/(xᵀ − 1) | 𝒮 = L²(ℤ_T; ℝᴺ) (§6) | `Signals.PeriodicVectorSignal`, `Signals.PhasorVector` |
| Shift | multiplication by x | generators of G: time shift, twisted shift, cyclic phase shift, J, K | `Symmetry.ISymmetryGroup.Generators`, `Symmetry.SymmetryGroups` |
| Filter algebra 𝒜 | polynomials in the shift | the commutant 𝒜(G) (Axiom, §6) | `Operators.OperatorClass` |
| Spectrum | one-dimensional pieces | isotypic blocks of type ℝ, ℂ or ℍ (Thm 1) | `Symmetry.CommutantAnalysis`, `Symmetry.IsotypicComponent` |
| Fourier transform | DFT | 2-D DFT for ℤₙ × ℤ_T (Thm 3); Sₙ, Cₙ (Thm 8) | `Transforms.JointDft`, `Transforms.SequenceTransform`, `Transforms.ClarkeTransform` |
| Frequency response | scalars | one mᵢ × mᵢ matrix over 𝔻ᵢ per block per frequency | `Operators.ConvolutionOperator.TransferMatrices`, `.TransferSurface` |
| (new) distance to the model | — | ρ_G by group averaging (Thm 2) | `Operators.EquivariantProjection` |
| (new) geometry inside a block | — | circular components and polarization planes (Thms 6, 10) | `Polarization` |

`SymmetrySignalModel` puts the triple (𝒜, ℳ, Φ) for a chosen G in one object.

## Theorem-to-code map

| Paper | Statement (short) | Code | Test (Appendix A id) |
| --- | --- | --- | --- |
| §6 | signal space, phasor space ℂⁿ ≅ ℝ²ⁿ with J, K | `PeriodicVectorSignal`, `PhasorVector.J/K` | — |
| §6 Axiom | 𝒜(G) = commutant of G | `OperatorClass.Contains` | T1, T3 |
| Thm 1 | End_Γ(V) ≅ ⊕ M_mᵢ(𝔻ᵢ), dim = Σ mᵢ² dim 𝔻ᵢ | `CommutantAnalysis.Basis/Dimension/SchurPrediction`, `FiniteMatrixGroup.CharacterPrediction` | T1 |
| Cor 1.1 | SO(N), N ≥ 3: scalars only | `RotationGroup` | T1 |
| Cor 1.2 | TOPs torus: one complex gain per plane | `TorusGroup` | T1 |
| Cor 1.3 | cyclic ladder 4n, 2n², 2n, n | `SymmetryGroups.CyclicPhaseShift…` | T1 |
| Thm 2 | 𝒫_G = orthogonal projection; ρ_G; nested identity | `EquivariantProjection`, `ComplexStructureSplit` | T2 |
| Prop 3.1 | Zu = Sₙ diag(λ) Sₙᴴ u; the draft route gives Λu | `CirculantOperator.ApplyViaSequences/ApplyViaBalancedSets/DraftRoute` | C2 |
| §3.2 | (1, α, α²) is negative sequence in abc order | `SequenceTransform.Label` | C1 |
| Thm 3 | 𝒜(Γ × shifts) = convolutions with Ĥ(m) ∈ End_Γ; 2-D DFT | `ConvolutionOperator`, `JointDft` | T3 |
| Thm 4 | H² = −P₀; LTI ⇒ commutes with H ⇒ A₋ = 0 | `HilbertTransform` | T4 |
| Cor 4.1 | analytic map is an isometry onto ⊕ ℂⁿ | `AnalyticMap` | T4 |
| Thm 5 | rotating-frame operators couple ω with 2ω₀ − ω | `RotatingFrameOperator`, `SymmetryGroups.TwistedTimeShift` | T5 |
| Thm 6, Cor 6.1 | z = αe₊ + βe₋; Fortescue = Clarke-plane polarization | `PolarizationDecomposition`, `CircularComponent` | T6 |
| Thm 7 (corrected in v5) | Q_N ∈ SO(2N), Q⁴ = I, McClellan–Parks multiplicities; fractional path; spin-lift period 8 only for N ≡ 0, 3 (mod 4) | `RealifiedDftRotor` (`SpinLiftPeriod`) | T7, `CartanStructureTests` |
| Thm 8 | sparse Clarke → sequence map, entries {0, ±1, ±1/√2}, P/N transfers | `SparseSequenceRealization` | T8 |
| Thm 9 | Parseval, real pairing, self-conjugate sectors, reciprocity, order four | `SpectralInvariants`, `CirculantOperator.ReciprocityGap` | T3, C3 |
| Thm 10 | sₖ·sₖ = [2k ≡ 0]; sequence components are circles | `Isotropy` | T9 |
| §16, Prop 10.2 | three-step polarized harmonic spectrum; fixed vs adaptive planes | `PolarizedHarmonicSpectrum`, `PlaneMode` | T9 |
| §15 Table 4 (v5) | the ladder of operator classes, with the four v5 rows | `Ladder.OperatorLadder.Table4` | — |
| Thm 11 (§18) | F = exp(jK), K = (π/4)(I + R − 2H); real projectors ¼(I ± H)(I ± R); eigenblades; B_N; fractional path Fᵗ = Σ e^{jtθ}P | `Transforms.DftCartanStructure` | V1, `CartanStructureTests` |
| Thm 11(d), Cor 11.2 | closed rotor; S_N⁴ = (−1)^{mⱼ+m₋ⱼ}; scalar part 0 | `Transforms.SpinLift` (Jordan–Wigner Clifford matrices), `DftCartanStructure.SpinLiftPeriod` | V1 |
| Cor 11.1 | dim commutant of Q_N = (2m₁)² + (2m₋₁)² + 2(mⱼ + m₋ⱼ)² | `DftCartanStructure.PredictedCommutantDimension` | V1 |
| Thm 12 (§19.1) | dihedral Dₙ = ⟨P, R⟩: real-type planes, ⊕ M_c(ℝ) blocks, non-commutative class; with J = reciprocal circuits | `Symmetry.DihedralSymmetry`, `SymmetryGroups.Dihedral*`, `OperatorLadder.DihedralRungs` | `DihedralSymmetryTests` |
| Thm 12(c), Prop 12.1 (§19.2) | Dₙ × U(1)_J on c circuits: dim 2c²(⌊n/2⌋ + 1); double-circuit sequence networks Z(0) = zs + 2zm, Z(±) = zs − zm; ladder 24, 16, 8 | `DihedralSymmetry.OnCircuits/DecompositionOnCircuits`, `Operators.MultiCircuitSequenceNetwork`, `OperatorLadder.CircuitRungs` | V2, `NonAbelianV5Tests` |
| Thm 13 (§19.3) | SU(2) on Jones vectors is quaternionic: commutant ℍ = ⟨I, i, 𝐣, 𝐤⟩, M_m(ℍ) on m modes, ℂ with U(1); time-invariant ⇒ no 𝐣, 𝐤 part | `Symmetry.DualPolarizationSymmetry`, `SpecialUnitaryPolarizationGroup` | V2, `NonAbelianV5Tests` |
| Thm 14 (§20) | channel maps commute with any channel-uniform analysis (STFT, analytic map, bin grouping); tight-frame energy per piece and tile | `TimeFrequency.ChannelUniformAnalysis` | V3, `TimeFrequencyTests` |
| Thm 15 (§20) | instantaneous polarization; Bedrosian condition; Lyon's instantaneous components; precession of unresolved tones | `TimeFrequency.InstantaneousPolarization` | V3, `TimeFrequencyTests` |
| Thm 16 (§21) | steered convolution = h₁ ∗ x + T_{h⊥}; positively homogeneous, not odd; additive iff h⊥ = 0; stabilizer equivariance | `Nonlinear.SteeredConvolution`, `Nonlinear.SteeringFields.MinimalRotor` | V4, `SteeredConvolutionTests` |
| Thm 17 (§21) | linear steering only for N = 1, 2, 4, 8 (Hurwitz); ℂ, ℍ, 𝕆 left multiplication | `SteeringFields.LeftMultiplication` (Cayley–Dickson) | V4 |
| Thm 18, Prop 18.1 (§21) | Haar projection 𝒫(T_h) = h₁ ∗ x; Wiener kernel h₁I + h⊥e₁ᵀ/(N − 1) − e₁h⊥ᵀ | `SteeredConvolution.HaarAverage/WienerKernel`, `SteeringFields.StabilizerFactor` | V4 |
| Thm 19 (§22) | blockwise passivity (Re H ≥ 0); projection keeps passivity and gain; certificate ‖A − 𝒫A‖ < ε | `Passivity.PassivityAnalysis`, `PassivityCertificate` | V5, `PassivityTests` |
| Thm 20 (§22) | rotating-frame passivity by augmented mirror blocks; memoryless r ≥ |b|, ρ_J ≤ 1/√2 | `RotatingFrameOperator.AugmentedBlock/IsPassive/FromMultipliers`, `Passivity.MemorylessPassivity` | V5 |
| Thm 21 (§22) | per-sequence loop tests; unbalance margin δ (Bauer–Fike) | `Passivity.BalancedStability` | V5 |
| Thm 1, any group | type, multiplicity and matching bases of all pieces, computed from the group | `Symmetry.ModeDecomposition`, `Symmetry.Mode` | `ModeDecompositionTests` |
| Thm 19, state-space models | exact minimum over all frequencies for each mode, lossless poles, storage function | `Passivity.StateSpaceModel`, `CausalPassivity` | `CausalPassivityTests` |
| Thm 21, loops that are not normal | the largest safe complex unbalance for each mode | `Passivity.StabilityMargin` | `CausalPassivityTests` |
| §5, D1 | Dalal's rotor convolution is not additive unless h ∥ e₁ | existing `QuadraticSpaces.Signals.VectorSignals.VVConvolve` | D1 |

The tests live in the separate project `NuGA.NET.Tests/SymmetryOperators/` and are named by these ids (T, C, D from
Appendix A; V1–V5 are the v5 checks of Appendix B). Run them with `dotnet test NuGA.NET.Tests` from the solution
folder. `PaperExampleTests` has ten of the worked examples and the communications examples of v6.

## What changed in v5

| Change in the paper | Change in the code |
| --- | --- |
| Theorem 7: spin-lift period is 8 only for N ≡ 0, 3 (mod 4), 4 otherwise | `RealifiedDftRotor`: comments corrected, new `SpinLiftPeriod` and `Cartan`; `Generator` and `FractionalPath` now use the closed form of Theorem 11 instead of a real-Schur logarithm (same API, same endpoints, error of R(½)² − Q down from 1.5e-14 to 1.2e-15 at N = 8) |
| §18 Theorem 11, Cor 11.1–11.2 (new) | `DftCartanStructure`, `SpinLift`, `DftEigenvalue` |
| §19 Theorem 12 (the dihedral case, which v5 quotes from walkthrough S17) | citations in `DihedralSymmetry`, `SymmetryGroups.Dihedral`, `OperatorLadder` changed from "§17" to Theorem 12 |
| §19.2 Theorem 12(c), Prop 12.1 (new) | `DihedralSymmetry.OnCircuits`, `DecompositionOnCircuits`, `MultiCircuitSequenceNetwork`, `OperatorLadder.CircuitRungs` |
| §19.3 Theorem 13 (new) | `DualPolarizationSymmetry`, `SpecialUnitaryPolarizationGroup` |
| §20 Theorems 14–15 (new) | namespace `TimeFrequency` |
| §21 Theorems 16–18, Prop 18.1 (new) | namespace `Nonlinear` |
| §22 Theorems 19–21 (new) | namespace `Passivity`, plus Theorem 20 members on `RotatingFrameOperator` |
| Table 4: four new rows, Theorem 20 on the rotating-frame row | `OperatorLadder.Table4` (12 rows) |

Nothing was renamed or removed, so code written against the v4 library still compiles.

## Conventions

- **Indices** are 0-based everywhere: channels i, samples t, sequences k, harmonics m (negative frequency −m is bin
  T − m). The draft's 1-based bin n + 2 − k becomes n − k.
- **Signals** are flat row-major arrays, index t·N + i. A channel matrix g acts on signals as I_T ⊗ g, a time matrix
  τ as τ ⊗ I_N.
- **Phasor embedding**: z ∈ ℂⁿ ↦ (Re z, Im z) ∈ ℝ²ⁿ; phase plane k is (coordinate k, coordinate k + n); J rotates
  each plane by +90° (J² = −I); K negates the imaginary half.
- **Sequence transform**: α = e^{j2π/n}, sₖ = (α^{ik})ᵢ/√n, q = Sₙᴴu, so bin k carries sₖ. In abc order the positive
  sequence is bin n − 1.
- **DFTs** are unitary (1/√L) except the amplitude phasor x̂(m) = (2/T)Σ x(t)e^{−j2πmt/T} of `AnalyticMap`, for which
  x(t) = Σ Re(x̂(m) e^{j2πmt/T}).
- **Hilbert transform**: multiplier −j·sign(m), zero at DC and (even T) Nyquist; Theorem 4 holds on 𝒮₀.
- **Polarization**: e_± = (p ± jq)/√2; the e₋ circle turns p → q (sense +1), the e₊ circle p → −q (sense −1).
- **Continuous groups** (U(1), SO(N), tori) are described by Lie-algebra generators for the commutant and by a
  closed-form Haar average.

## Dihedral symmetry (Theorem 12, §19)

v4 listed non-abelian channel groups as an open problem (its §17). `Symmetry.DihedralSymmetry` worked out the first
one, Dₙ = ⟨P, R⟩ with P the cyclic phase shift and R the phase-order reversal (keep a, swap b ↔ c), and v5 states it
as Theorem 12, quoting the walkthrough's output as its verification.

| Group, space | Pieces (Theorem 1) | dim 𝒜(G) | Transfer object |
| --- | --- | --- | --- |
| Dₙ on ℝⁿ | zero, (even n) alternating, ⌊(n−1)/2⌋ planes, all real type, m = 1 | ⌊n/2⌋ + 1 | one real gain per piece (symmetric circulants) |
| Dₙ on ℝ²ⁿ (no J) | same pieces, multiplicity 2 | 4(⌊n/2⌋ + 1) | one 2 × 2 real matrix per piece: non-commutative |
| Dₙ × U(1)_J on ℝ²ⁿ | same pieces, complex type, m = 1 | 2(⌊n/2⌋ + 1) | one complex gain per piece: balanced reciprocal circuits |
| Dₙ × U(1)_J on ℂⁿ ⊗ ℂᶜ (c circuits, Thm 12(c)) | same pieces, complex type, m = c | 2c²(⌊n/2⌋ + 1) | one c × c complex matrix per piece (Prop 12.1) |

The reflection anticommutes with the rotation that makes each ℤₙ plane complex type, so each plane becomes real
type. That is why the class with J is the reciprocal circuits (λₖ = λ_{n−k}): Theorem 9(d) follows from symmetry.
`TransferBlocks` and `FromTransferBlocks` write out the isomorphism 𝒜(Dₙ) ≅ ⊕_ρ M_c(ℝ), and the tests check that
it multiplies blocks correctly. The walkthroughs are `Walkthroughs/S17_DihedralSymmetry.cs` (kept under its v4 name)
and `Walkthroughs/S19_NonAbelianCases.cs` (double-circuit line and dual polarization).

## Filters, covariances and margins

These parts are new in the versions 0.9.0 and 0.10.0.

`Filtering/SymmetricKalmanFilter` runs the Kalman filter of a linear system that commutes with a group. It splits the system
into small independent filters and gives the same result as `LinearKalmanFilter` of `QuadraticSpaces/Filtering`, whose README
has examples. For 180 states a step took 1.3 ms in place of 90 ms. `Filters` returns copies of the small filters.

| Class | Use |
| --- | --- |
| `Symmetry.ModeDecomposition` | The modes of any group: type, multiplicity, transfer blocks, distance from the class |
| `SymmetricFiltering` | The steady state of a symmetric filter, one small problem for each mode, and the average of a covariance |
| `PolyphaseTracker` | Sequences, harmonics and frequencies of a polyphase signal, sample by sample, with a smoother |
| `Polarization.UncertainEllipse` | Semi-axes, plane and direction of the ellipse of an uncertain phasor |
| `CovarianceSymmetry` | Shares of a covariance for a chain of groups, circularity, a test, an estimate from few samples, the loss from averaged noise |
| `RotatingFrameFilter` | A filter with constant matrices in a turning frame, and the mirror part of its covariance (Theorem 5) |
| `WienerFilter`, `SteadyResponse` | The best filter for given spectra, and the transfer matrices of a steady Kalman filter and its smoother |
| `PoseSymmetry` | The entries of the covariance of a pose that are zero because of the symmetry of the markers |
| `Passivity.StateSpaceModel`, `Passivity.StabilityMargin` | Passivity and the safe unbalance, without a grid of frequencies |

```csharp
// Three phases at 50 Hz with the noise 0.05. Phase a falls to 40% at 0.1 s.
var random = new Random(1);
var noise = new MathNet.Numerics.Distributions.Normal(0, 0.05, random);
var volts = DenseMatrix.Create(400, 3, (k, p) =>
    (p == 0 && k >= 200 ? 0.4 : 1) * Math.Cos(2 * Math.PI * (50 * k / 2000.0 - p / 3.0)) + noise.Sample());

var tracker = new PolyphaseTracker(new PolyphaseModel(2000, [50], Covariance.FromVariance(3, 0.0025), 1));
var live = tracker.Track(volts);
var later = tracker.Smooth();
var before = later[100].Amplitudes; // about 0, 0 and 1 for the zero, negative and positive sequence
var after = later[300].Amplitudes; // about 0.2, 0.2 and 0.8
var deviation = live[300].AmplitudeDeviations[2]; // about 0.045

// The ellipse of the three voltages.
var (phasors, covariance) = later[300].GetPhasePhasors();
var ellipse = new UncertainEllipse(phasors, covariance);
var size = (ellipse.SemiMajor, ellipse.SemiMinor);
var tilt = ellipse.TiltDeviations.Minor;
```

```csharp
// The modes of any group. Here they are three planes of complex type.
var windings = new ModeDecomposition(SymmetryGroups.DualThreePhase());
var dimension = windings.Dimension; // 6 numbers for each symmetric matrix

// The eigenvalues of this loop are at -1, but an unbalance of the size 0.05 makes it unstable.
var margin = new StabilityMargin(DenseMatrix.OfArray(new double[,] { { -1, 20 }, { 0, -1 } }));
var (safe, eigenvalues) = (margin.Margin, margin.EigenvalueMargin);

// Three coupled lines with R = 0.1, seen as admittances.
var one = DenseMatrix.CreateIdentity(3);
var inverse = (0.7 * one + 0.3 * DenseMatrix.Create(3, 3, 1)).Inverse();
var lines = new StateSpaceModel(-0.1 * inverse, inverse, one, new DenseMatrix(3, 3));
var isPassive = lines.GetPassivity(new ModeDecomposition(SymmetryGroups.CyclicChannelShift(3))).IsPassive;
```

The process noise of the tracker is a setting. If it is not known, use a `NoiseEstimate` (see the README of
`QuadraticSpaces/Filtering`). With a `RobustLoss`, the tracker gives wrong samples a small weight. With an
unknown frequency, a filter can lock on a wrong one in rare cases. The smoother corrected this in all tests.

## Not covered (deliberately)

- Check C4 (the draft's 15° in-plane rotation) needs the draft's matrices R₁, R₂, which the paper does not
  reproduce.
- These open problems of §23: multicomponent nonstationary separation, an input–output theory of the nonlinear part
  of steered operators (and octonionic equivariance), LPTV passivity with many
  sidebands, and unbalance margins that are sharp for real perturbations.
- Theorem 21(a)'s generalized Nyquist criterion for rational loops: the library gives the per-block eigenvalue tests
  for state matrices, not a Nyquist plot.
- Kalman filters around the steered convolutions of §21, and an automatic choice of the number of tones.
