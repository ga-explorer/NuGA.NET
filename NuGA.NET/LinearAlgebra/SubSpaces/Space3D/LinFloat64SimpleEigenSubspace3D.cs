using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Text;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.LinearMaps.Space3D;
using NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Reflection;
using NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Rotation;
using NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Scaling;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.SubSpaces.Space3D;

/// <summary>
/// Represents a simple eigen subspace 3-D.
/// </summary>
public sealed class LinFloat64SimpleEigenSubspace3D :
    ILinFloat64Subspace3D
{
    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 3;

    /// <summary>
    /// Gets the subspace dimensions.
    /// </summary>
    public int SubspaceDimensions
        => Subspace.SubspaceDimensions;

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public IEnumerable<LinFloat64Vector3D> BasisVectors
        => Subspace.BasisVectors;

    /// <summary>
    /// Gets the subspace.
    /// </summary>
    public ILinFloat64Subspace3D Subspace { get; }

    /// <summary>
    /// Gets the eigenvalue.
    /// </summary>
    public Complex EigenValue { get; }


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64SimpleEigenSubspace3D"/> type.
    /// </summary>
    /// <param name="eigenValue">The eigen value.</param>
    /// <param name="eigenVector">The eigen vector.</param>
    public LinFloat64SimpleEigenSubspace3D(Complex eigenValue, MathNet.Numerics.LinearAlgebra.Vector<Complex> eigenVector)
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

            var u = (re.L2Norm() >= im.L2Norm() ? re : im).ToVector3D();

            Subspace = LinFloat64LineSubspace3D.CreateFromVector(u);

            return;
        }

        var eigenValueRealPart = eigenValue.Real;
        var eigenValueImagPart = eigenValue.Imaginary;

        if (eigenValueImagPart.IsNearZero())
        {
            if (eigenValueRealPart.IsNearZero())
            {
                // Eigen value is near zero
                Subspace = LinFloat64NullSubspace3D.Instance;

                // Make sure the eigen vector is near zero
                Debug.Assert(
                    eigenVector.L2Norm().IsNearZero()
                );
            }
            else
            {
                var u =
                    eigenVector.Real().ToVector3D();

                // Eigen value is real
                Subspace = LinFloat64LineSubspace3D.CreateFromVector(u);

                Debug.Assert(
                    !eigenVector.Real().IsNearZero()
                );
            }
        }
        else
        {
            // Eigen value is complex
            var u = eigenVector.Imaginary().ToVector3D();
            var v = eigenVector.Real().ToVector3D();

            Subspace = LinFloat64PlaneSubspace3D.CreateFromVectors(u, v);
        }
    }


    /// <summary>
    /// Gets the vector projection polar angle.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle GetVectorProjectionPolarAngle(LinFloat64Vector3D vector)
    {
        return Subspace.GetVectorProjectionPolarAngle(vector);
    }

    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool NearContains(LinFloat64Vector3D vector, double tolerance = 1E-12D)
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
    public bool NearContains(ILinFloat64Subspace3D subspace, double tolerance = Float64Utils.DefaultTolerance)
    {
        return subspace.SubspaceDimensions <= SubspaceDimensions &&
               subspace.BasisVectors.All(v => NearContains(v, tolerance));
    }


    /// <summary>
    /// Gets the planar rotation.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation3D GetPlanarRotation()
    {
        if (Subspace is not LinFloat64PlaneSubspace3D planeSubspace)
            throw new InvalidOperationException();

        var angle = EigenValue.GetPhaseAsPolarAngle();

        return LinFloat64PlanarRotation3D.CreateFromOrthonormalVectors(
            planeSubspace.BasisVector1,
            planeSubspace.BasisVector2,
            angle
        );
    }

    /// <summary>
    /// Gets the planar rotations.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<LinFloat64PlanarRotation3D> GetPlanarRotations()
    {
        if (Subspace is LinFloat64PlaneSubspace3D planeSubspace)
        {
            var angle = EigenValue.GetPhaseAsPolarAngle();

            yield return LinFloat64PlanarRotation3D.CreateFromOrthonormalVectors(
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
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<LinFloat64HyperPlaneNormalReflection3D> GetHyperPlaneNormalReflectionMaps()
    {
        if (Subspace is LinFloat64PlaneSubspace3D planeSubspace)
        {
            var angle = EigenValue.GetPhaseAsPolarAngle();

            var (r1, r2) =
                LinFloat64PlanarRotation3D.CreateFromOrthonormalVectors(
                    planeSubspace.BasisVector1,
                    planeSubspace.BasisVector2,
                    angle
                ).GetHyperPlaneReflectionPair();

            yield return r1;
            yield return r2;
        }
        else if (Subspace is LinFloat64LineSubspace3D lineSubspace)
        {
            if (EigenValue.IsNearMinusOne())
                yield return LinFloat64HyperPlaneNormalReflection3D.Create(lineSubspace.BasisVector);
        }
    }

    /// <summary>
    /// Gets the vector directional scaling maps.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<LinFloat64VectorDirectionalScaling3D> GetVectorDirectionalScalingMaps()
    {
        if (Subspace is LinFloat64PlaneSubspace3D planeSubspace)
        {
            var angle = EigenValue.GetPhaseAsPolarAngle();

            var (r1, r2) =
                LinFloat64PlanarRotation3D.CreateFromOrthonormalVectors(
                    planeSubspace.BasisVector1,
                    planeSubspace.BasisVector2,
                    angle
                ).GetHyperPlaneReflectionPair();

            yield return r1.ToVectorDirectionalScaling();
            yield return r2.ToVectorDirectionalScaling();
        }
        else if (Subspace is LinFloat64LineSubspace3D lineSubspace)
        {
            var r1 =
                lineSubspace.BasisVector.CreateDirectionalScaling3D(EigenValue.Real);

            yield return r1.ToVectorDirectionalScaling();
        }
    }


    /// <inheritdoc />
    public override string ToString()
    {
        var composer = new StringBuilder();

        composer.AppendLine($"Dimensions: {SubspaceDimensions}");
        composer.AppendLine($"Eigen Value: {EigenValue}");

        if (SubspaceDimensions == 2)
        {
            var angle =
                EigenValue.GetPhaseAsPolarAngle();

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

    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsValid()
    {
        return Subspace.IsValid() && !double.IsNaN(EigenValue.Real) && !double.IsNaN(EigenValue.Imaginary);
    }

    /// <summary>
    /// Gets the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3D GetVectorProjection(LinFloat64Vector3D vector)
    {
        return Subspace.GetVectorProjection(vector);
    }

    /// <summary>
    /// Gets the vector rejection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3D GetVectorRejection(LinFloat64Vector3D vector)
    {
        return Subspace.GetVectorRejection(vector);
    }

}