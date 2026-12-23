using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Text;
using MathNet.Numerics;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Reflection;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Rotation;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Scaling;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.SubSpaces.SpaceND;

/// <summary>
/// Represents a simple eigen subspace.
/// </summary>
public sealed class LinFloat64SimpleEigenSubspace :
    ILinFloat64Subspace
{
    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => Subspace.VSpaceDimensions;

    /// <summary>
    /// Gets the subspace dimensions.
    /// </summary>
    public int SubspaceDimensions
        => Subspace.SubspaceDimensions;

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public IEnumerable<LinFloat64Vector> BasisVectors
        => Subspace.BasisVectors;

    /// <summary>
    /// Gets the subspace.
    /// </summary>
    public ILinFloat64Subspace Subspace { get; }

    /// <summary>
    /// Gets the eigenvalue.
    /// </summary>
    public Complex EigenValue { get; }


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64SimpleEigenSubspace"/> type.
    /// </summary>
    /// <param name="eigenValue">The eigen value.</param>
    /// <param name="eigenVector">The eigen vector.</param>
    public LinFloat64SimpleEigenSubspace(Complex eigenValue, MathNet.Numerics.LinearAlgebra.Vector<Complex> eigenVector)
    {
        EigenValue = eigenValue;

        if (eigenValue.IsNearOne())
        {
            // Eigen value is real one. A complex eigen-solver may return the
            // real eigenvector multiplied by an arbitrary unit phase e^{iφ},
            // so taking the imaginary part can produce a near-zero vector and
            // a NaN line subspace; take the larger of the real and imaginary
            // parts instead (always at least 1/sqrt(2) of the norm).
            var re = eigenVector.Real();
            var im = eigenVector.Imaginary();

            var u = (re.L2Norm() >= im.L2Norm() ? re : im).ToArray().ToLinVector();

            Subspace = LinFloat64LineSubspace.CreateFromVector(u);

            return;
        }

        var eigenValueRealPart = eigenValue.Real;
        var eigenValueImagPart = eigenValue.Imaginary;

        if (eigenValueImagPart.IsNearZero())
        {
            if (eigenValueRealPart.IsNearZero())
            {
                // Eigen value is near zero
                Subspace = LinFloat64NullSubspace.Create(eigenVector.Count);

                // Make sure the eigen vector is near zero
                Debug.Assert(
                    eigenVector.L2Norm().IsNearZero()
                );
            }
            else
            {
                // Eigen value is real. A complex eigen-solver may return the real eigenvector
                // multiplied by an arbitrary unit phase e^{iφ}, so its real part can be tiny or
                // even zero; take the larger of the real and imaginary parts, which is always
                // at least 1/√2 of the eigenvector's norm.
                var re = eigenVector.Real();
                var im = eigenVector.Imaginary();

                var u = (re.L2Norm() >= im.L2Norm() ? re : im).ToArray().ToLinVector();

                Subspace = LinFloat64LineSubspace.CreateFromVector(u);
            }
        }
        else
        {
            // Eigen value is complex
            var u = eigenVector.Imaginary().ToArray().ToLinVector();
            var v = eigenVector.Real().ToArray().ToLinVector();

            Subspace = LinFloat64PlaneSubspace.CreateFromSpanningVectors(u, v);
        }
    }


    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool NearContains(LinFloat64Vector vector, double tolerance = 1E-12D)
    {
        return Subspace.NearContains(vector, tolerance);
    }

    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="subspace">The subspace.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool NearContains(ILinFloat64Subspace subspace, double tolerance = Float64Utils.DefaultTolerance)
    {
        return subspace.SubspaceDimensions <= SubspaceDimensions &&
               subspace.BasisVectors.All(v => NearContains(v, tolerance));
    }


    /// <summary>
    /// Gets the vector to vector rotation.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorToVectorRotation GetVectorToVectorRotation()
    {
        if (Subspace is not LinFloat64PlaneSubspace planeSubspace)
            throw new InvalidOperationException();

        var angle = EigenValue.GetPhaseAsPolarAngle();

        return LinFloat64VectorToVectorRotation.CreateFromSpanningVectors(
            planeSubspace.BasisVector1,
            planeSubspace.BasisVector2,
            angle
        );
    }

    /// <summary>
    /// Gets the vector to vector rotation maps.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<LinFloat64VectorToVectorRotation> GetVectorToVectorRotationMaps()
    {
        if (Subspace is LinFloat64PlaneSubspace planeSubspace)
        {
            var angle = EigenValue.GetPhaseAsPolarAngle();

            yield return LinFloat64VectorToVectorRotation.CreateFromSpanningVectors(
                planeSubspace.BasisVector1,
                planeSubspace.BasisVector2,
                angle
            );
        }
    }

    /// <summary>
    /// Gets the hyperplane normal reflection maps.
    /// </summary>
    /// <returns>The result.</returns>
    public IEnumerable<LinFloat64HyperPlaneNormalReflection> GetHyperPlaneNormalReflectionMaps()
    {
        if (Subspace is LinFloat64PlaneSubspace planeSubspace)
        {
            var angle = EigenValue.GetPhaseAsPolarAngle();

            var (r1, r2) =
                LinFloat64VectorToVectorRotation.CreateFromSpanningVectors(
                    planeSubspace.BasisVector1,
                    planeSubspace.BasisVector2,
                    angle
                ).GetHyperPlaneReflectionPair();

            yield return r1;
            yield return r2;
        }
        else if (Subspace is LinFloat64LineSubspace lineSubspace)
        {
            if (EigenValue.IsNearMinusOne())
                yield return LinFloat64HyperPlaneNormalReflection.Create(lineSubspace.BasisVector);
        }
    }

    /// <summary>
    /// Gets the vector directional scaling maps.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<LinFloat64VectorDirectionalScaling> GetVectorDirectionalScalingMaps()
    {
        if (Subspace is LinFloat64PlaneSubspace planeSubspace)
        {
            var angle = EigenValue.GetPhaseAsPolarAngle();

            var (r1, r2) =
                LinFloat64VectorToVectorRotation.CreateFromSpanningVectors(
                    planeSubspace.BasisVector1,
                    planeSubspace.BasisVector2,
                    angle
                ).GetHyperPlaneReflectionPair();

            yield return r1.ToVectorDirectionalScaling();
            yield return r2.ToVectorDirectionalScaling();
        }
        else if (Subspace is LinFloat64LineSubspace lineSubspace)
        {
            var r1 =
                lineSubspace.BasisVector.CreateDirectionalScaling(EigenValue.Real);

            yield return r1.ToVectorDirectionalScaling();
        }
    }

    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return Subspace.IsValid() &&
               !EigenValue.IsNaN();
    }

    /// <summary>
    /// Gets the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetVectorProjection(LinFloat64Vector vector)
    {
        return Subspace.GetVectorProjection(vector);
    }

    /// <summary>
    /// Gets the vector projection polar angle.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle GetVectorProjectionPolarAngle(LinFloat64Vector vector)
    {
        return Subspace.GetVectorProjectionPolarAngle(vector);
    }

    /// <summary>
    /// Gets the vector rejection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetVectorRejection(LinFloat64Vector vector)
    {
        return Subspace.GetVectorRejection(vector);
    }


    /// <inheritdoc />
    public override string ToString()
    {
        var composer = new StringBuilder();

        composer.AppendLine($"Dimensions: {SubspaceDimensions}");
        composer.AppendLine($"Eigen Value: {EigenValue}");

        if (SubspaceDimensions == 2)
        {
            var angle = EigenValue.GetPhaseAsPolarAngle();

            composer.AppendLine($"Rotation Angle: {angle}");
        }

        var j = 1;
        foreach (var vector in BasisVectors)
        {
            composer.AppendLine($"Basis Vector {j}: {vector}");

            j++;
        }

        return composer.ToString();
    }
}