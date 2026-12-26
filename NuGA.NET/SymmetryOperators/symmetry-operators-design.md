# Symmetry-indexed operator theory: C# design for NuGA.NET

Dec 21, 2026 · @Ahmad

> This is the design document from before the implementation. The implemented library differs in some names. The
> `README.md` in this folder has the current map from the theory to the classes.
>
> - The tests are grouped into fewer classes than the verification plan lists: `SequenceAndCirculantTests` (C1 to C3),
>   `CommutantAnalysisTests` (T1), `EquivariantProjectionTests` (T2), `TimeSymmetryTests` (T3 to T5),
>   `PolarizationTests` (T6, T9) and `TransformTests` (T7, T8, D1).
> - Operators are plain MathNet matrices, so there is no `RealLinearOperator` class, and `SignalSpace` does not exist.
> - `ModeDecomposition`, the `Filtering` namespace, `StateSpaceModel` and `StabilityMargin` came later (version 0.10.0).
> - `OperatorLadder` has the methods `CyclicRungs`, `DihedralRungs` and `CircuitRungs` in place of `Rungs`.

## Summary

The theory fits in one new folder, `NuGA.NET/SymmetryOperators/`, with six namespaces that follow the paper’s own chain: choose a symmetry group G, take its commutant as the filter class, decompose the signal space into G’s irreducible pieces, and read each filter as one small matrix per piece. That chain is exactly Algebraic Signal Processing’s signal model (filters, signals, Fourier transform, frequency response), with the symmetry group as the free parameter.

The six namespaces are `Signals` (the signal space), `Symmetry` (groups, averaging, commutants, Theorem 1), `Operators` (the operator classes of Theorems 2–5 and 9), `Transforms` (DFT, sequence and Clarke transforms, DFT rotor, Theorems 3, 7, 8), `Polarization` (Theorem 6, the three-step spectrum of §16 and Theorem 10), and `Ladder` (the Table 4 classification). Every type names the definition or theorem it implements in its XML comment.

About a third of the numerical machinery already exists: `SignalFft` gives the DFT for any length, `VectorSignals` gives Dalal’s rotor convolution and per-plane spectra, `RealSchurMatrixFunctions` gives the matrix exponential and logarithm for the DFT rotor path, and the GA processor renders planes as bivectors. The group theory, commutants, sequence and Clarke transforms, Hilbert and rotating-frame operators, and the polarization decomposition are new.

Design decisions (1 to 3 confirmed by Ahmad; details in Plan):

1. New top-level folder `SymmetryOperators/` and namespace `NuGA.NET.SymmetryOperators`, rather than extending `QuadraticSpaces/Signals`.
2. Dense MathNet matrices (`Matrix<double>`, `Matrix<Complex>`) for operators; signals stay flat `double[]` like `VectorSignals`.
3. A separate xUnit test project, `NuGA.NET.Tests`, with one test per check in the paper’s Appendix A.
4. Teaching sizes first: operators as explicit matrices on spaces up to a few hundred dimensions, with fast paths (FFT, circulant eigenvalues) where the theory gives one.

## How the theory reads as Algebraic Signal Processing

In Algebraic Signal Processing (Püschel and Moura), a signal model is a triple (A, M, Φ): an algebra of filters A, a module of signals M, and a coordinate map Φ from sample arrays into M. Choosing the shift fixes everything else: filters are what the shift generates, the spectrum is the decomposition of M into irreducible submodules, and the Fourier transform is the map onto that decomposition. The symmetry-indexed theory keeps this chain and replaces “the shift” by “a symmetry group G”, so one C# class, `SymmetrySignalModel`, can carry the whole triple for any chosen G.

| ASP concept | Finite-time ASP (DFT model) | Symmetry-indexed theory (paper section) | C# home |
| --- | --- | --- | --- |
| Signal module M | ℂ\[x\]/(xᵀ − 1) | 𝒮 = L²(ℤT; ℝᴺ), real N-channel periodic signals (§6) | `Signals.PeriodicVectorSignal`, `Signals.SignalSpace` |
| Coordinate map Φ | s ↦ Σ sₜ xᵗ | sample array ↦ flat vector of length T·N (§6) | `SignalSpace.FromSamples`, `ToCoordinates` |
| Shift | multiplication by x | generators of G: time shift, twisted shift, channel permutation, J, K (§6) | `Symmetry.ISymmetryGroup.Generators` |
| Filter algebra A | polynomials h(x), commutative | commutant 𝒜(G) = {A real-linear : Ag = gA} (Axiom, §6); non-commutative in general | `Operators.OperatorClass` |
| Shift-invariance | A is commutative | A commutes with every g ∈ G | `RealLinearOperator.CommutesWith(G)` |
| Spectrum | one-dimensional pieces ℂ\[x\]/(x − ωᵏ) | isotypic blocks Wᵢ^mᵢ of real, complex or quaternionic type (Thm 1) | `Symmetry.IsotypicComponent`, `IrreducibleType` |
| Fourier transform | DFT matrix | projection onto the isotypic blocks: 2-D DFT for ℤn × ℤT (Thm 3), sequence transform Sₙ, Clarke Cₙ (Thm 8) | `Transforms.JointDft`, `SequenceTransform`, `ClarkeTransform` |
| Frequency response | scalars h(ωᵏ) | one mᵢ × mᵢ matrix over ℝ, ℂ or ℍ per block per frequency (Thms 1, 3) | `ConvolutionOperator.TransferMatrices`, `TransferSurface` |
| Convolution theorem | the DFT diagonalizes filters | the transform block-diagonalizes 𝒜(G) (Thm 3) | test T3 |
| Not in ASP: distance to the class |  | ρG(A) = ‖A − 𝒫G(A)‖ / ‖A‖ by group averaging (Thm 2) | `Operators.EquivariantProjection` |
| Not in ASP: geometry inside a block |  | circular components and polarization planes (Thms 6, 10) | `Polarization` namespace |

The one real departure from classical ASP is the filter algebra. A single shift generates a commutative algebra, so each spectral piece is one-dimensional and the frequency response is a scalar. A channel group with repeated or quaternionic irreducibles has a non-commutative commutant (a sum of matrix algebras), so the frequency response becomes a small matrix per piece. The code keeps that visible: `IsotypicComponent.TransferDimension` reports mᵢ² · dim 𝔻ᵢ for each piece.

## Architecture

The folder order follows the paper’s dependency order: signals, then groups, then operators, then transforms, then polarization, then the ladder that ties them together. Each namespace depends only on those above it.

```text
NuGA.NET/SymmetryOperators/
  README.md                        theory-to-code index (this map, kept in the repo)
  SymmetrySignalModel.cs           the ASP triple for a chosen G (§6, §16)
  Signals/                         §6  signal space 𝒮 and phasor space ℂⁿ ≅ ℝ²ⁿ
    PeriodicVectorSignal.cs
    SignalSpace.cs
    PhasorVector.cs
    HarmonicSpectrum.cs
  Symmetry/                        §6–7  groups, Haar averaging, Schur structure
    ISymmetryGroup.cs
    FiniteMatrixGroup.cs
    CircleGroup.cs                 U(1) generated by a complex structure (J or H)
    RotationGroup.cs               SO(N)
    TorusGroup.cs                  SO(2)ᴹ, Dalal's TOPs
    ProductGroup.cs
    SymmetryGroups.cs              factories: cyclic, J, K, time shift, twisted shift
    IrreducibleType.cs
    IsotypicComponent.cs
    CommutantAnalysis.cs           Thm 1, Cor 1.1–1.3, Table 3
  Operators/                       §8–11, §14
    RealLinearOperator.cs
    OperatorClass.cs               𝒜(G)
    EquivariantProjection.cs       Thm 2
    CirculantOperator.cs           Prop 3.1, Thm 9(d)
    ConvolutionOperator.cs         Thm 3
    HilbertTransform.cs            Thm 4, Cor 4.1
    RotatingFrameOperator.cs       Thm 5
    SpectralInvariants.cs          Thm 9
  Transforms/                      §9, §13
    UnitaryDft.cs                  wraps QuadraticSpaces.Signals.SignalFft
    JointDft.cs                    2-D DFT over ℤn × ℤT (Thm 3)
    AnalyticMap.cs                 Cor 4.1
    SequenceTransform.cs           Sₙ, Fortescue (§3.1, §3.2)
    ClarkeTransform.cs             generalized Clarke Cₙ (§13)
    SparseSequenceRealization.cs   Thm 8
    RealifiedDftRotor.cs           Thm 7
  Polarization/                    §12, §16
    PolarizationDecomposition.cs   Thm 6, Cor 6.1
    CircularComponent.cs
    Isotropy.cs                    Thm 6(d), Thm 10
    PolarizedHarmonicSpectrum.cs   §16 definition, Prop 10.2
  Walkthroughs/                    runnable examples, one per Part III section
  Ladder/                          §15
    SymmetryRung.cs
    OperatorLadder.cs              Table 4 with ρG per rung
NuGA.NET.Tests/SymmetryOperators/  one test class per theorem (Appendix A)
(walkthroughs live in SymmetryOperators/Walkthroughs/, one per Part III section)
```

Namespaces are `NuGA.NET.SymmetryOperators.Signals`, `.Symmetry`, `.Operators`, `.Transforms`, `.Polarization` and `.Ladder`. Each file opens with a header comment naming its paper section and the defining formula, so a reader can go from any class back to the text.

## Concept-to-code map

Every numbered result of Part III, plus the corrections of Part I that change code, has one home. The last column names the Appendix A check that becomes its unit test.

| Paper item | What it says | C# home | Test |
| --- | --- | --- | --- |
| §6 Signals | 𝒮 = L²(𝕋; ℝᴺ); phasor space ℂⁿ realified as ℝ²ⁿ with J on planes (μₖ, μₖ₊ₙ) | `PeriodicVectorSignal`, `PhasorVector.ToRealified`, `PhasorVector.J` |  |
| §6 Symmetry | compact Γ on V plus plain shifts Tₛ or twisted shifts Tₛ^ω₀ | `ISymmetryGroup`, `SymmetryGroups.TimeShift`, `SymmetryGroups.TwistedTimeShift` | T5 |
| §6 Axiom | 𝒜(G) = commutant of G | `OperatorClass.Contains(A, tol)` | T1 |
| Thm 1 | EndΓ(V) ≅ ⊕ M\_mᵢ(𝔻ᵢ); dim = Σ mᵢ² dim 𝔻ᵢ | `CommutantAnalysis.Basis(G)`, `.Dimension(G)`, `.SchurPrediction(components)` | T1 |
| Cor 1.1 | SO(N), N ≥ 3: only scalars; N = 2: ℂ | `RotationGroup.Average` (returns tr(A)/N · I or A₊) | T1 |
| Cor 1.2 | TOPs torus: one complex gain per plane | `TorusGroup`, `OperatorClass.PerPlaneGains` | T1 |
| Cor 1.3 | cyclic ladder: dims 4n, 2n², 2n, n | `SymmetryGroups.CyclicPhaseShift`, `QuarterTurn`, `PhasorConjugation`, `ProductGroup` | T1 |
| Thm 2 | group average 𝒫G is the orthogonal projection onto 𝒜(G); ρG; nested Pythagoras | `EquivariantProjection.Project`, `.Rho`, `.Nested(G₁, G₂)` | T2 |
| Thm 3 | 𝒜(Γ × shifts) = convolutions with Ĥ(ω) ∈ EndΓ, Ĥ(−ω) = conj Ĥ(ω); 2-D DFT for ℤn × ℤT | `ConvolutionOperator`, `.TransferMatrices()`, `JointDft`, `TransferSurface` | T3 |
| Thm 4 | H² = −I on 𝒮₀; LTI operators commute with H; A₋ = ½(A + HAH) = 0 | `HilbertTransform`, `RealLinearOperator.ComplexLinearPart(J)`, `.ConjugateLinearPart(J)` | T4 |
| Cor 4.1 | analytic map is an isometry onto ⊕ ℂⁿ (direct sum = tensor product) | `AnalyticMap.Forward`, `.Inverse` | T4 |
| Thm 5 | rotating-frame operators: Y(ω) = a(ω−ω₀)X(ω) + b(ω−ω₀) conj X(2ω₀−ω) | `RotatingFrameOperator`, `.MirrorBin(m)`, `.PairRho(m)`, `.FromDqGains(g, d)` | T5 |
| Thm 6 | z = αe₊ + βe₋ in the polarization plane; radii, ellipse axes; isotropy w·w = 0 | `PolarizationDecomposition.Decompose(z)`, `CircularComponent`, `Isotropy.IsIsotropic` | T6 |
| Cor 6.1 | Fortescue = polarization in the Clarke plane | `PolarizationDecomposition.InPlane(z, plane)` with the Clarke plane | T6 |
| Thm 7 | realified DFT Qₙ ∈ SO(2N), Q⁴ = I, McClellan–Parks multiplicities, fractional path exp(tB) | `RealifiedDftRotor.Matrix`, `.EigenvalueMultiplicities()`, `.FractionalPath(t)`, `.ToRotorSequence()` | T7 |
| Thm 8 | q₀ = Z₀, qₖ = (Z\_c,k − jZ\_s,k)/√2, qₙ₋ₖ = (Z\_c,k + jZ\_s,k)/√2, qₙ/₂ = Z\_alt | `ClarkeTransform`, `SparseSequenceRealization.TransferMatrix`, `.PlaneTransfers` | T8 |
| Thm 9 | Parseval, real pairing, self-conjugate sectors, reciprocity, order four | `SpectralInvariants`, `CirculantOperator.IsReciprocal` | T3, C3 |
| Thm 10 | sₖ·sₖ = 1 iff 2k ≡ 0 (mod n), else 0; sequence components are circles | `Isotropy.SequenceSelfProduct(n, k)`, `PolarizedHarmonicSpectrum` | T9 |
| §16 Definition | three steps: harmonics, symmetry pieces, circular components | `PolarizedHarmonicSpectrum.Analyze(x, model)`, `.Reconstruct()` | T9 |
| Prop 10.2 | symmetry-fixed planes are linear; signal-adaptive planes are not | `PlaneMode.SymmetryFixed` vs `PlaneMode.SignalAdaptive` | T9 |
| §15 Table 4 | the ladder of operator classes | `OperatorLadder.Rungs`, `.Classify(A)` |  |
| Prop 3.1 | correct sequence-domain filtering: Zu = Sₙ diag(λ) Sₙᴴu | `CirculantOperator.ApplyViaSequences(u)`, `.ApplyViaBalancedSets(u)` | C2 |
| §3.2 | abc order: positive sequence (1, α², α), negative (1, α, α²) | `SequenceTransform.Label(k, PhaseOrder.Abc)` | C1 |
| §4–5, D1 | Dalal’s rotor convolution is non-additive unless h is along e₁ | existing `VectorSignals.VVConvolve`, used as a counterexample | D1 |

## Type designs

These are signatures, not final code. Bodies, validation and XML comments come in the implementation step.

### Signals (§6)

A signal is an element of 𝒮 = L²(ℤT; ℝᴺ). Storage is a flat row-major `double[]` of length T·N, the same layout as `VectorSignals`, so both APIs interoperate without copying.

```csharp
public sealed class PeriodicVectorSignal            // x : ℤT → ℝᴺ
{
    public int Period { get; }                      // T
    public int Channels { get; }                    // N
    public double this[int t, int i] { get; }       // xᵢ(t), t taken mod T
    public ReadOnlySpan<double> Sample(int t);      // x(t) ∈ ℝᴺ
    public PeriodicVectorSignal Shift(int s);       // (Tₛ x)(t) = x(t − s)
    public double InnerProduct(PeriodicVectorSignal y); // ⟨x, y⟩ = Σₜ x(t)·y(t)
    public double Energy { get; }
    public static PeriodicVectorSignal FromSamples(double[] flat, int channels);
    public static PeriodicVectorSignal Sinusoid(int period, double[] amplitudes, double[] phases, int harmonic);
}

public sealed class PhasorVector                    // z ∈ ℂⁿ at one frequency
{
    public Complex[] Values { get; }
    public double[] ToRealified();                  // (Re z₀..Re zₙ₋₁, Im z₀..Im zₙ₋₁): planes (μₖ, μₖ₊ₙ)
    public static PhasorVector FromRealified(double[] mu);
    public static Matrix<double> J(int n);          // quarter-turn, J² = −I
    public static Matrix<double> K(int n);          // phasor conjugation
}

public sealed class HarmonicSpectrum                // x̂(m) ∈ ℂᴺ, m = 0..T−1
```

### Symmetry (§6–7, Thm 1)

A group is defined by how it acts on a real space and by its Haar average. The average is the one operation every later theorem needs, so it sits on the interface.

```csharp
public interface ISymmetryGroup
{
    string Name { get; }
    int Dimension { get; }                          // dim of the real space it acts on
    IReadOnlyList<Matrix<double>> Generators { get; }
    Matrix<double> Average(Matrix<double> a);       // 𝒫G(A) = ∫ g A g⁻¹ dg  (Thm 2)
}

public sealed class FiniteMatrixGroup : ISymmetryGroup   // closure of generators; average = (1/|G|) Σ g A gᵀ
public sealed class CircleGroup : ISymmetryGroup         // U(1) = {exp(φJ)}; average = (A − JAJ)/2 = A₊
public sealed class RotationGroup : ISymmetryGroup       // SO(N); N ≥ 3: tr(A)/N · I (Cor 1.1)
public sealed class TorusGroup : ISymmetryGroup          // SO(2)ᴹ on ℝ²ᴹ (Cor 1.2)
public sealed class ProductGroup : ISymmetryGroup        // commuting actions; average = 𝒫₁ ∘ 𝒫₂

public static class SymmetryGroups
{
    public static FiniteMatrixGroup CyclicChannelShift(int n);       // ℤn on ℝⁿ
    public static FiniteMatrixGroup CyclicPhaseShift(int n);         // ℤn on ℝ²ⁿ
    public static CircleGroup QuarterTurn(int n);                    // U(1)_J on ℝ²ⁿ
    public static FiniteMatrixGroup PhasorConjugation(int n);        // ⟨K⟩
    public static FiniteMatrixGroup TimeShift(int period, int channels);              // ℤT on 𝒮
    public static FiniteMatrixGroup TwistedTimeShift(int period, int baseBin);        // Tₛ^ω₀ on z = xα + j xβ
    public static ProductGroup ChannelAndTime(ISymmetryGroup channel, int period);   // Γ × ℤT on 𝒮
}

public enum IrreducibleType { Real = 1, Complex = 2, Quaternionic = 4 }   // value = dimℝ 𝔻
public sealed record IsotypicComponent(IrreducibleType Type, int IrrepDimension, int Multiplicity,
                                       Matrix<double> Projector)
{
    public int TransferDimension => Multiplicity * Multiplicity * (int)Type;   // m² dim 𝔻
}

public static class CommutantAnalysis
{
    public static Matrix<double> Basis(ISymmetryGroup g, double tol = 1e-10); // null space of (I⊗g − gᵀ⊗I)
    public static int Dimension(ISymmetryGroup g, double tol = 1e-10);
    public static IReadOnlyList<IsotypicComponent> Decompose(ISymmetryGroup g); // via the commutant's centre
    public static int SchurPrediction(IEnumerable<IsotypicComponent> parts);
}
```

### Operators (§8–11, §14)

```csharp
public sealed class RealLinearOperator               // A : ℝᴰ → ℝᴰ, dense
{
    public Matrix<double> Matrix { get; }
    public double[] Apply(double[] x);
    public RealLinearOperator Compose(RealLinearOperator b);
    public bool CommutesWith(ISymmetryGroup g, double tol = 1e-12);
    public RealLinearOperator ComplexLinearPart(Matrix<double> j);    // A₊ = (A − JAJ)/2
    public RealLinearOperator ConjugateLinearPart(Matrix<double> j);  // A₋ = (A + JAJ)/2
}

public sealed class OperatorClass                    // 𝒜(G), the ASP filter algebra
{
    public ISymmetryGroup Symmetry { get; }
    public bool Contains(RealLinearOperator a, double tol = 1e-12);
    public int Dimension { get; }                    // = CommutantAnalysis.Dimension
    public RealLinearOperator Random(Random rng);    // 𝒫G of a random matrix
}

public static class EquivariantProjection            // Thm 2
{
    public static RealLinearOperator Project(RealLinearOperator a, ISymmetryGroup g);
    public static double Rho(RealLinearOperator a, ISymmetryGroup g);
    public static NestedResidual Nested(RealLinearOperator a, ISymmetryGroup g1, ISymmetryGroup g2);
}
public sealed record NestedResidual(double ToSmall, double ToLarge, double Between); // ‖·‖² Pythagoras

public sealed class CirculantOperator                // balanced circuit Z on ℂⁿ
{
    public Complex[] FirstColumn { get; }
    public Complex[] Eigenvalues { get; }            // λₖ, Z sₖ = λₖ sₖ
    public Complex[] Apply(Complex[] u);
    public Complex[] ApplyViaSequences(Complex[] u);     // Sₙ diag(λ) Sₙᴴ u  (Prop 3.1)
    public Complex[] ApplyViaBalancedSets(Complex[] u);  // Σ Z(qₖ sₖ)
    public bool IsReciprocal(double tol);            // Z = Zᵀ ⇒ λₖ = λₙ₋ₖ (Thm 9d)
}

public sealed class ConvolutionOperator              // Thm 3: y(t) = Σₛ h(s) x(t − s), h(s) ∈ ℝᴺˣᴺ
{
    public static ConvolutionOperator FromKernel(double[][,] h);
    public static ConvolutionOperator FromTransfer(Matrix<Complex>[] hHat);   // checks Ĥ(−m) = conj Ĥ(m)
    public PeriodicVectorSignal Apply(PeriodicVectorSignal x);              // FFT path
    public Matrix<Complex>[] TransferMatrices();                            // Ĥ(m)
    public Complex[,] TransferSurface();                                    // H(k, m) when Ĥ(m) is circulant
    public RealLinearOperator ToMatrix();                                   // T·N × T·N, for tests
}

public sealed class HilbertTransform                 // Thm 4: multiplier −j·sign(ω), channel-wise
{
    public PeriodicVectorSignal Apply(PeriodicVectorSignal x);
    public static RealLinearOperator Matrix(int period, int channels);
    public static RealLinearOperator ZeroMeanProjector(int period, int channels); // P₀: drop DC and Nyquist
}

public sealed class RotatingFrameOperator            // Thm 5, on z = xα + j xβ
{
    public int BaseBin { get; }                      // m₀
    public Complex[] A { get; }                      // a(m), complex-linear part
    public Complex[] B { get; }                      // b(m), conjugate part
    public static RotatingFrameOperator FromDqGains(int period, int baseBin, double dGain, double qGain);
    public Complex[] Apply(Complex[] z);
    public int MirrorBin(int m);                     // 2m₀ − m (mod T)
    public double PairRho(int m);                    // |b| / √(|a|² + |b|²) for one mirror pair
}
```

### Transforms (§9, §13)

```csharp
public static class UnitaryDft                       // wraps SignalFft; forward scaled by 1/√N
public static class JointDft                         // X(k, m) over ℤn × ℤT (Thm 3)
{
    public static Complex[,] Forward(PeriodicVectorSignal x);
    public static PeriodicVectorSignal Inverse(Complex[,] spectrum);
}
public static class AnalyticMap                      // Cor 4.1: x ↦ (x̂(m)), m = 1..T/2 − 1, scaled by √(T/2)

public sealed class SequenceTransform                // Sₙ, columns sₖ = (α^{ik})ᵢ / √n, α = e^{j2π/n}
{
    public Matrix<Complex> Matrix { get; }
    public Complex[] BalancedSet(int k);             // sₖ
    public Complex[] Analyze(Complex[] u);           // q = Sₙᴴ u
    public Complex[] Synthesize(Complex[] q);        // u = Sₙ q
    public static SequenceLabel Label(int n, int k, PhaseOrder order);  // §3.2
}

public sealed class ClarkeTransform                  // generalized Clarke Cₙ, real orthonormal
{
    public Matrix<double> Matrix { get; }
    public ClarkeComponents Analyze(Complex[] u);    // Z₀, Z_c,k, Z_s,k, Z_alt
}

public sealed class SparseSequenceRealization        // Thm 8
{
    public Matrix<double> TransferMatrix { get; }    // 2n × 2n, entries {0, ±1, ±1/√2}
    public IReadOnlyList<PlaneTransfer> PlaneTransfers { get; }   // P and N transfers
    public Complex[] ClarkeToSequence(ClarkeComponents z);
}
public sealed record PlaneTransfer(PlaneTransferKind Kind, int SourcePlane, int TargetPlane, double Weight);

public sealed class RealifiedDftRotor                // Thm 7
{
    public Matrix<double> Matrix { get; }            // Qₙ ∈ SO(2N)
    public (int One, int MinusOne, int MinusJ, int J) EigenvalueMultiplicities();
    public Matrix<double> Generator { get; }         // B = log Q (RealSchurMatrixFunctions.LogOfOrthogonal)
    public Matrix<double> FractionalPath(double t);  // exp(tB), discrete fractional Fourier transform
    public LinFloat64OrthogonalLinearMapSequence ToReflectionSequence();
}
```

### Polarization (§12, §16)

```csharp
public sealed record CircularComponent(Complex Coefficient, int Sense,      // +1 or −1
                                       double[] P, double[] Q)              // oriented plane basis
{
    public double Radius => Coefficient.Magnitude / Math.Sqrt(2);
    public XGaFloat64Bivector Plane(XGaFloat64Processor ga);                // p ∧ q, the GA view
    public double[] Evaluate(double omegaT);                                // Re(c e± e^{jωt})
}

public sealed record PolarizationResult(CircularComponent Plus, CircularComponent Minus,
                                        double SemiMajor, double SemiMinor, bool IsLinear);

public static class PolarizationDecomposition       // Thm 6
{
    public static PolarizationResult Decompose(Complex[] z, double tol = 1e-12);   // signal-adaptive plane
    public static PolarizationResult InPlane(Complex[] z, double[] p, double[] q); // fixed plane (Cor 6.1)
}

public static class Isotropy                         // Thm 6(d), Thm 10
{
    public static Complex BilinearSquare(Complex[] w);    // w·w, no conjugation
    public static bool IsIsotropic(Complex[] w, double tol);
    public static Complex SequenceSelfProduct(int n, int k); // sₖ·sₖ
}

public enum PlaneMode { SymmetryFixed, SignalAdaptive }    // Prop 10.2
public sealed class PolarizedHarmonicSpectrum        // §16: harmonics → pieces → circles
{
    public static PolarizedHarmonicSpectrum Analyze(PeriodicVectorSignal x, SymmetrySignalModel model,
                                                    PlaneMode mode = PlaneMode.SymmetryFixed);
    public CircularComponent this[int harmonic, int piece, int sense] { get; }
    public double Energy { get; }
    public PeriodicVectorSignal Reconstruct();
}
```

### Model and ladder (§6, §15)

```csharp
public sealed class SymmetrySignalModel              // the ASP triple for a chosen G
{
    public ISymmetryGroup Symmetry { get; }
    public SignalSpace Signals { get; }              // M and Φ
    public OperatorClass Filters { get; }            // A = 𝒜(G)
    public IReadOnlyList<IsotypicComponent> Spectrum { get; }
    public Complex[][] Fourier(PeriodicVectorSignal x);             // coordinates per piece
    public Matrix<Complex>[] FrequencyResponse(RealLinearOperator a); // restriction per piece
}

public sealed record SymmetryRung(string Name, ISymmetryGroup Group, string OperatorClass,
                                  string Transform, string TransferObject, string Source);
public static class OperatorLadder
{
    public static IReadOnlyList<SymmetryRung> Rungs(int channels, int period);
    public static IReadOnlyList<(SymmetryRung Rung, double Rho)> Classify(RealLinearOperator a);
}
```

## What existing NuGA.NET code covers

The existing code covers the numerical engines and Dalal’s side of the theory; it has nothing on groups, commutants or sequence components. Nothing listed here needs to change: the new code calls it.

| Existing code | What it does | Paper concept | How the new code uses it |
| --- | --- | --- | --- |
| `QuadraticSpaces/Signals/SignalFft.Transform` | radix-2 FFT plus Bluestein for any length; numpy sign convention, unnormalized forward | DFT of §9, Thm 3 | engine behind `UnitaryDft`, `JointDft`, `HilbertTransform`, `ConvolutionOperator` |
| `SignalFft.FftFrequencies` | bin frequencies | harmonic index m | bin bookkeeping |
| `VectorSignals.VVConvolve`, `VVConvolveAt` | Dalal–Sandoval rotor (VV) convolution | Dalal (4.29f), Prop 10.2, check D1 | counterexample: test shows non-additivity unless h is along e₁ |
| `VectorSignals.Decompose`, `RotationMatrices`, `SimilarityMatrices` | polar scale-rotation of each sample | the input-adaptive rotor of \[2\] | contrast with the linear class in the walkthrough |
| `VectorSignals.CanonicalPlanes`, `PlanarComponents`, `PlanarSpectra`, `PlanarSpectraDft`, `PlanarInverseDft` | per-plane complex components and spectra for fixed planes | TOPs torus, Cor 1.2; Step 3 with fixed planes (§16) | per-plane gains in `TorusGroup`; cross-check for `PolarizedHarmonicSpectrum` |
| `VectorSignals.SandwichFourierTransform` | Dalal’s bivector-exponential Fourier transform in one plane | Dalal’s FT, §12 | cross-check: equals the ± circular coefficients for that plane |
| `Matrices/MatrixFunctions/RealSchurMatrixFunctions.LogOfOrthogonal`, `ExpOfSkewSymmetric` | real Schur log and exp | fractional DFT path R(t) = exp(tB), Thm 7 | `RealifiedDftRotor.Generator`, `.FractionalPath` |
| `LinearAlgebra/LinearMaps/SpaceND/LinFloat64OrthogonalLinearMapSequence.CreateFromMatrix` | orthogonal matrix to a sequence of reflections and rotations | the rotor of Qₙ in Spin(2N) | `RealifiedDftRotor.ToReflectionSequence` |
| `GeometricAlgebra` (`XGaFloat64Processor.Euclidean`, `XGaFloat64Bivector`, `XGaFloat64PureRotor`) | sparse Euclidean GA | polarization planes as bivectors, circles as bivector exponentials | `CircularComponent.Plane`, walkthrough output |
| `Matrices/Orthogonal/DenseVectorsOrthonormalizer` | Gram–Schmidt on dense vectors | oriented basis (p, q) of the polarization plane | `PolarizationDecomposition` |
| MathNet.Numerics 5.0 (already referenced) | dense real and complex matrices, SVD, Kronecker | commutant null space, projections | all operator matrices |
| FluentAssertions 8.12 (already referenced) | assertions | Appendix A checks | test project |

What is missing and gets written new: group abstractions and Haar averages, commutant and isotypic analysis, circulant and sequence transforms, generalized Clarke, the sparse realization, the realified DFT rotor, the Hilbert and rotating-frame operators, the polarization decomposition, the three-step spectrum, and a test project. The main project is currently an `Exe` with no tests.

## Conventions

The code fixes one convention for each choice the paper flags, and states it in the XML comment of every type it touches.

- **Indices.** Everything is 0-based: channels i = 0..N−1, samples t = 0..T−1, sequences k = 0..n−1, harmonics m = 0..T−1 with negative frequency −m stored at T−m. The paper’s 1-based draft bins (n+2−k) become n−k.
- **Storage.** Signals are flat row-major `double[]`, index t·N + i, the `VectorSignals` layout. Operators are MathNet `Matrix<double>` on the same flattening; complex data uses `System.Numerics.Complex`.
- **DFT.** `SignalFft` computes X(m) = Σₜ x(t) e^{−j2πmt/T} with no scaling. `UnitaryDft` divides by √T, so Parseval holds with no factor. Then q = Sₙᴴu is exactly the unitary forward DFT across channels.
- **Sequence transform.** α = e^{j2π/n}, sₖ = (α^{ik})ᵢ / √n (the draft’s positive-exponent form), q = Sₙᴴu, so bin k carries the balanced set sₖ (§3.2).
- **Sequence labels.** In abc phase order, the positive-sequence set is (1, α², α) and lands in bin n−1 = 2 for n = 3; (1, α, α²) is negative sequence. `SequenceTransform.Label` returns this, so the code never repeats the v3 mislabel.
- **Realified phasors.** z ∈ ℂⁿ maps to μ = (Re z, Im z) ∈ ℝ²ⁿ; J rotates each plane (μₖ, μₖ₊ₙ) by +90°, so J² = −I. This matches the embedding of the draft and of Montoya–Eid.
- **Hilbert transform.** Multiplier −j·sign(m) with m in (−T/2, T/2); DC and, for even T, Nyquist are zeroed. Theorem 4 holds on 𝒮₀ only, and the tests use P₀.
- **Rotating frame.** z = xα + j xβ, frame bin m₀, mirror bin 2m₀ − m mod T.
- **Clarke matrix Cₙ.** Rows 1/√n, √(2/n) cos(2πki/n), √(2/n) sin(2πki/n) for k = 1..⌊(n−1)/2⌋, then (−1)ⁱ/√n for even n.
- **Tolerances.** Absolute, default 1e-12, as in the rest of NuGA.NET (`Float64Utils.DefaultTolerance`); null-space rank uses a relative SVD threshold.

## Verification plan

Each check in the paper’s Appendix A becomes one xUnit test, named by its ID, with a fixed random seed and the paper’s value as the bound. A passing suite therefore reproduces the paper’s verification record in C#.

| ID | Check | Test class.method | Pass bound |
| --- | --- | --- | --- |
| C1 | S₃u = √3 · Fortescue analysis; (1, α, α²) is negative sequence in abc | `SequenceTransformTests.C1_*` | 1e-15; label equality |
| C2 | draft route misses Zu; Prop 3.1 routes match Zu, 200 random circulants | `CirculantOperatorTests.C2_*` | correct routes ≤ 1e-14; draft route median > 0.5 |
| C3 | λ₁ = λ₂ for symmetric circulants, not for general ones | `CirculantOperatorTests.C3_Reciprocity` | 1e-15 vs > 0.1 |
| C4 | R₂(+15°)R₁ equals the orthonormal Clarke block; −15° does not | `ClarkeTransformTests.C4_*` | 1e-15 vs > 0.3 |
| T1 | commutant dimension = Schur prediction, 37 group/space pairs (Table 3) | `CommutantAnalysisTests.T1_Table3` (theory data) | exact integers |
| T2 | group average = least-squares projection; idempotent; ρ identity; nested Pythagoras | `EquivariantProjectionTests.T2_*` | 1e-14 |
| T3 | 2-D convolution theorem; real pairing; Parseval (n = 3, T = 12) | `JointDftTests.T3_*` | 1e-13 |
| T4 | H² + P₀ = 0; H cos = sin; \[A, H\] = 0 for circulants; analytic-map isometry | `HilbertTransformTests.T4_*` | 1e-14 |
| T5 | rotating-frame operator commutes with twisted, not plain, shifts; bins {9, 3}; ρ = 0.242536 | `RotatingFrameOperatorTests.T5_*` | 1e-13; ρ to 1e-6 |
| T6 | polarization: reconstruction, Parseval, circles, semi-axes; Fortescue = Clarke-plane polarization | `PolarizationTests.T6_*` | 1e-13 (semi-axes analytic, no grid) |
| T7 | Qₙ orthogonal, det 1, Q⁴ = I, McClellan–Parks multiplicities, N = 2..9 | `RealifiedDftRotorTests.T7_*` | 1e-14; exact counts |
| T8 | sparse formulas, orthogonality, entries {0, ±1, ±1/√2}, ≤ 2 per row, 10 nonzeros at n = 3 | `SparseSequenceRealizationTests.T8_*` | 1e-14; exact counts |
| T9 | isotropy sₖ·sₖ; circles vs lines; three-step Parseval and reconstruction; additivity of fixed vs adaptive planes | `PolarizedHarmonicSpectrumTests.T9_*` | 1e-14; adaptive median > 0.1 |
| D1 | Dalal VV convolution non-additive for general h, additive for h along e₁ | `DalalConvolutionTests.D1_*` (uses existing `VectorSignals.VVConvolve`) | median > 0.05 vs 1e-14 |

Two checks change shape on purpose. T6 measures the ellipse semi-axes from the closed form (|α| ± |β|)/√2 rather than a 4001-point grid, so its bound tightens from 1.5e-5 to rounding. T1 covers all 37 cases behind Table 3 as theory data: n = 3 to 8 for the five cyclic rows (30 cases); N = 2 to 6 for SO(N); M = 2, 3 for the torus.

## Implementation plan and open questions

The build runs in five phases, each ending with its Appendix A tests green, so every phase leaves a working, teachable slice.

1. **Foundations.** Test project, `Signals`, `UnitaryDft`, `ISymmetryGroup` with `FiniteMatrixGroup` and `CircleGroup`, `RealLinearOperator`. Tests: T2 on ℤ₃ × ⟨J⟩.
2. **Channel symmetry.** `CommutantAnalysis`, the remaining groups and factories, `IsotypicComponent`, `OperatorClass`, `EquivariantProjection`. Tests: T1, T2.
3. **Sequences and phasors.** `SequenceTransform`, `CirculantOperator`, `ClarkeTransform`, `SparseSequenceRealization`, `RealifiedDftRotor`. Tests: C1–C4, T7, T8.
4. **Time symmetry.** `JointDft`, `ConvolutionOperator`, `HilbertTransform`, `AnalyticMap`, `RotatingFrameOperator`, `SpectralInvariants`. Tests: T3, T4, T5.
5. **Geometry and synthesis.** `Isotropy`, `PolarizationDecomposition`, `PolarizedHarmonicSpectrum`, `SymmetrySignalModel`, `OperatorLadder`, the D1 counterexample, the README map and one walkthrough per Part III section. Tests: T6, T9, D1.

Decisions and open questions:

- Decided: the code goes in its own top-level `SymmetryOperators/` folder.
- Decided: a separate unit test project, `NuGA.NET.Tests`, is added to the solution.
- Decided: the walkthroughs go in `SymmetryOperators/Walkthroughs/`.
- Open: dihedral and other non-abelian groups (open problem, §17). Should `FiniteMatrixGroup` support them now, which the design allows, or should they wait?
- Open: the general LPTV harmonic transfer function (§15, \[19, 20\]) beyond Theorem 5’s single mirror sideband, and the N-phase Cartan eigenblades (§17), stay out of scope unless you want them.

Sources: Symmetry\_Indexed\_Operator\_Theory\_v4.pdf (Part III and Appendix A), Algebraic Signal Processing Theory (Püschel and Moura, arXiv cs/0612077), and the NuGA.NET source tree in the project files.

## Status after the v5 update (23 Dec 2026)

The two open questions above are closed. Dihedral symmetry was implemented on `FiniteMatrixGroup` and is now
Theorem 12 of v5. The N-phase Cartan eigenblades are Theorem 11 of v5 and are implemented in
`Transforms/DftCartanStructure.cs`. The general LPTV harmonic transfer function stays out of scope (v5 §23 lists LPTV
passivity as open). v5's Part IV added three namespaces, `TimeFrequency`, `Nonlinear` and `Passivity`; the library
README has the full theorem-to-code map and a "What changed in v5" table.
