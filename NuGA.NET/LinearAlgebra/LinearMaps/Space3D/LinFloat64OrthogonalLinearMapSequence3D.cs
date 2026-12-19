using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Composers;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Reflection;
using NuGA.NET.LinearAlgebra.Float64.SubSpaces.Space3D;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D;

/// <summary>
/// A basic linear map is either a simple vector-to-vector rotation or a
/// directional vector scaling
/// </summary>
public sealed class LinFloat64OrthogonalLinearMapSequence3D :
    ILinFloat64UnilinearMap3D
{
    /// <summary>
    /// Creates an orthogonal linear map sequence 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64OrthogonalLinearMapSequence3D Create()
    {
        return new LinFloat64OrthogonalLinearMapSequence3D(
            LinFloat64RotationComposer3D.Create(),
            LinFloat64HyperPlaneNormalReflectionSequence3D.Create()
        );
    }

    /// <summary>
    /// Creates an orthogonal linear map sequence 3-D from matrix.
    /// </summary>
    /// <param name="matrix">The matrix.</param>
    /// <returns>The result.</returns>
    public static LinFloat64OrthogonalLinearMapSequence3D CreateFromMatrix(SquareMatrix3 matrix)
    {
        Debug.Assert(
            matrix.Determinant.Abs().IsNearOne()
        );

        var rotationSequence = LinFloat64RotationComposer3D.Create();
        var reflectionSequence = LinFloat64HyperPlaneNormalReflectionSequence3D.Create();

        var subspaceList =
            matrix.GetSimpleEigenSubspaces();

        foreach (var subspace in subspaceList)
        {
            if (subspace.SubspaceDimensions == 2)
            {
                var angle = subspace.EigenValue.GetPhaseAsPolarAngle();

                if (angle.IsZero())
                    continue;

                var planeSubspace =
                    (LinFloat64PlaneSubspace3D)subspace.Subspace;

                var sourceVector = planeSubspace.BasisVector1;
                var targetVector = planeSubspace.BasisVector2;

                rotationSequence.AppendRotation(sourceVector, targetVector, angle);
            }
            else if (subspace.SubspaceDimensions == 1)
            {
                var scalingFactor =
                    subspace.EigenValue.Real;

                var scalingVector =
                    ((LinFloat64LineSubspace3D)subspace.Subspace).BasisVector;

                if (scalingFactor.IsNearMinusOne())
                    reflectionSequence.AppendMap(scalingVector);
                else
                    throw new InvalidOperationException();
            }
            else
                throw new InvalidOperationException();
        }

        return new LinFloat64OrthogonalLinearMapSequence3D(
            rotationSequence,
            reflectionSequence
        );
    }

    /// <summary>
    /// Creates an orthogonal linear map sequence 3-D random.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="count">The count.</param>
    /// <returns>The result.</returns>
    public static LinFloat64OrthogonalLinearMapSequence3D CreateRandom(Random random, int count)
    {
        var matrix =
            LinFloat64HyperPlaneNormalReflectionSequence3D
                .CreateRandom(random, count)
                .ToSquareMatrix3();

        return CreateFromMatrix(matrix);
    }

    /// <summary>
    /// Creates an orthogonal linear map sequence 3-D random orthogonal.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="count">The count.</param>
    /// <returns>The result.</returns>
    public static LinFloat64OrthogonalLinearMapSequence3D CreateRandomOrthogonal(Random random, int count)
    {
        var mapSequence = Create();

        var vectorList =
            random.GetMathNetOrthonormalVectors(3, count);

        for (var i = 0; i < count / 2; i++)
        {
            var u = vectorList[2 * i].ToVector3D();
            var v = vectorList[2 * i + 1].ToVector3D();
            var angle = random.GetPolarAngle();

            mapSequence.RotationSequence.AppendRotation(u, v, angle);
        }

        if (count.IsOdd())
        {
            var u = vectorList[^1].ToVector3D();

            mapSequence.ReflectionSequence.AppendMap(u);
        }

        return mapSequence;
    }


    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => RotationSequence.VSpaceDimensions;

    /// <summary>
    /// Gets a value indicating whether swaps handedness.
    /// </summary>
    public bool SwapsHandedness
        => ReflectionSequence.Count.IsOdd();

    /// <summary>
    /// Gets a value indicating whether this object is rotation.
    /// </summary>
    public bool IsRotation
        => ReflectionSequence.Count == 0;

    /// <summary>
    /// Gets a value indicating whether this object is reflection.
    /// </summary>
    public bool IsReflection
        => RotationSequence.Count == 0;

    /// <summary>
    /// Gets a value indicating whether this object is scaling.
    /// </summary>
    public bool IsScaling
        => RotationSequence.Count == 0 &&
           ReflectionSequence.Count == 0;

    /// <summary>
    /// Gets a value indicating whether this object has rotation.
    /// </summary>
    public bool HasRotation
        => RotationSequence.Count > 0;

    /// <summary>
    /// Gets a value indicating whether this object has reflection.
    /// </summary>
    public bool HasReflection
        => ReflectionSequence.Count > 0;

    /// <summary>
    /// Gets the rotation sequence.
    /// </summary>
    public LinFloat64RotationComposer3D RotationSequence { get; }

    /// <summary>
    /// Gets the reflection sequence.
    /// </summary>
    public LinFloat64HyperPlaneNormalReflectionSequence3D ReflectionSequence { get; }

    /// <summary>
    /// Gets the map count.
    /// </summary>
    public int MapCount
        => RotationSequence.Count +
           ReflectionSequence.Count;


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64OrthogonalLinearMapSequence3D(LinFloat64RotationComposer3D rotationSequence, LinFloat64HyperPlaneNormalReflectionSequence3D reflectionSequence)
    {
        RotationSequence = rotationSequence;
        ReflectionSequence = reflectionSequence;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return RotationSequence.IsValid() &&
               ReflectionSequence.IsValid();
    }

    /// <summary>
    /// Determines whether this object is identity.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsIdentity()
    {
        if (RotationSequence.Count == 0 && ReflectionSequence.Count == 0)
            return true;

        for (var basisIndex = 0; basisIndex < VSpaceDimensions; basisIndex++)
        {
            var isSameVectorBasis =
                MapBasisVector(basisIndex).IsVectorBasis(basisIndex);

            if (!isSameVectorBasis) return false;
        }

        return true;
    }

    /// <summary>
    /// Determines whether this object is nearly identity, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        for (var basisIndex = 0; basisIndex < VSpaceDimensions; basisIndex++)
        {
            var isSameVectorBasis =
                MapBasisVector(basisIndex).IsNearVectorBasis(basisIndex, tolerance);

            if (!isSameVectorBasis) return false;
        }

        return true;
    }

    ///// <summary>
    ///// Test if all rotation planes and reflection normals in this sequence
    ///// are nearly pair-wise orthogonal
    ///// </summary>
    ///// <returns>The result.</returns>
    //public bool IsNearOrthogonalMapsSequence(double tolerance = Float64Utils.DefaultTolerance)
    //{
    //    if (ReflectionSequence.Count + 2 * RotationSequence.Count > VSpaceDimensions)
    //        return false;

    //    for (var i = 0; i < RotationSequence.Count; i++)
    //    {
    //        var u1 = RotationSequence[i].BasisVector1;
    //        var v1 = RotationSequence[i].GetRotatedBasisVector1();

    //        foreach (var reflection in ReflectionSequence)
    //        {
    //            var u2 = reflection.ReflectionNormal;

    //            if (!u1.IsNearOrthogonalTo(u2, tolerance)) 
    //                return false;
    //            if (!v1.IsNearOrthogonalTo(u2, tolerance)) 
    //                return false;
    //        }

    //        for (var j = i + 1; j < RotationSequence.Count; j++)
    //        {
    //            var u2 = RotationSequence[j].BasisVector1;
    //            var v2 = RotationSequence[j].GetRotatedBasisVector1();

    //            if (!u1.IsNearOrthogonalTo(u2, tolerance)) 
    //                return false;
    //            if (!u1.IsNearOrthogonalTo(v2, tolerance)) 
    //                return false;
    //            if (!v1.IsNearOrthogonalTo(u2, tolerance)) 
    //                return false;
    //            if (!v1.IsNearOrthogonalTo(v2, tolerance)) 
    //                return false;
    //        }
    //    }

    //    for (var i = 0; i < ReflectionSequence.Count; i++)
    //    {
    //        var u1 = ReflectionSequence[i].ReflectionNormal;

    //        for (var j = i + 1; j < ReflectionSequence.Count; j++)
    //        {
    //            var u2 = ReflectionSequence[j].ReflectionNormal;

    //            if (!u1.IsNearOrthogonalTo(u2, tolerance)) 
    //                return false;
    //        }
    //    }

    //    return true;
    //}


    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public double[] MapVectorInPlace(double[] vector)
    //{
    //    if (RotationSequence.Count > 0) 
    //        vector = RotationSequence.MapVectorInPlace(vector);

    //    if (ReflectionSequence.Count > 0)
    //        vector = ReflectionSequence.MapVectorInPlace(vector);

    //    return vector;
    //}

    /// <summary>
    /// Maps the basis vector.
    /// </summary>
    /// <param name="basisIndex">The basis index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapBasisVector(int basisIndex)
    {
        var vector =
            LinFloat64Vector3D.BasisVectors[basisIndex];

        if (RotationSequence.Count > 0)
            vector = RotationSequence.MapVector(vector);

        if (ReflectionSequence.Count > 0)
            vector = ReflectionSequence.MapVector(vector);

        return vector;
    }

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapVector(LinFloat64Vector3D vector)
    {
        var vector1 =
            vector.ToLinVector3D();

        if (RotationSequence.Count > 0)
            vector1 = RotationSequence.MapVector(vector1);

        if (ReflectionSequence.Count > 0)
            vector1 = ReflectionSequence.MapVector(vector1);

        return vector1;
    }

    /// <summary>
    /// Create a new sequence containing the minimum number of pair-wise
    /// orthogonal rotations and reflections equivalent to this one
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64OrthogonalLinearMapSequence3D ReduceSequence()
    {
        return CreateFromMatrix(this.ToSquareMatrix3());
    }


    /// <summary>
    /// Gets the basic linear map sequence inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64OrthogonalLinearMapSequence3D GetBasicLinearMapSequenceInverse()
    {
        // Must not mutate this sequence (SelfInverse() used to invert RotationSequence in place).
        // Note: (R⁻¹, F⁻¹) applies F⁻¹·R⁻¹, which equals (F·R)⁻¹ = R⁻¹·F⁻¹ only when R and F commute
        // (true for sequences built by CreateFromMatrix); GetInverseMap is exact in general.
        var rotationSequence =
            LinFloat64RotationComposer3D.CreateFromRotation(RotationSequence.GetInverseRotation());

        var reflectionSequence =
            ReflectionSequence.GetHyperPlaneReflectionSequenceInverse();

        return new LinFloat64OrthogonalLinearMapSequence3D(
            rotationSequence,
            reflectionSequence
        );
    }

    /// <summary>
    /// Gets the inverse map.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64UnilinearMap3D GetInverseMap()
    {
        // The map is orthogonal, so its inverse is its transpose.
        return CreateFromMatrix(this.ToSquareMatrix3().Transpose());
    }
}