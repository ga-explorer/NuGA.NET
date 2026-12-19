using System.Diagnostics;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Reflection;

/// <summary>
/// The reflection of R^n in the line spanned by a unit vector u:
/// x -> 2 (x . u) u - x. In contrast to a hyperplane reflection it negates the whole
/// (n-1)-dimensional complement of u, so its determinant is (-1)^(n-1) and it depends
/// on the dimension n = <see cref="VSpaceDimensions"/> of the space.
/// </summary>
public sealed class LinFloat64VectorReflection :
    LinFloat64ReflectionBase
{
    /// <summary>
    /// The unit vector u spanning the line of reflection.
    /// </summary>
    public LinFloat64Vector ReflectionVector { get; }

    /// <summary>
    /// The dimension n of the space the reflection acts on.
    /// </summary>
    public override int VSpaceDimensions { get; }

    /// <summary>
    /// True when n is even (the determinant is (-1)^(n-1)).
    /// </summary>
    public override bool SwapsHandedness
        => VSpaceDimensions % 2 == 0;


    /// <summary>
    /// Creates the reflection of R^<paramref name="dimensions"/> in the line spanned by
    /// the unit vector <paramref name="vector"/>.
    /// </summary>
    public LinFloat64VectorReflection(int dimensions, LinFloat64Vector vector)
    {
        Debug.Assert(vector.IsNearUnit());

        if (dimensions < vector.VSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(dimensions));

        VSpaceDimensions = dimensions;
        ReflectionVector = vector;
    }


    /// <inheritdoc />
    public override bool IsValid()
    {
        return ReflectionVector.IsValid() &&
               ReflectionVector.IsNearUnit();
    }

    /// <summary>
    /// True only in one dimension, where the reflection in the line is the identity.
    /// </summary>
    public override bool IsIdentity()
    {
        return VSpaceDimensions == 1;
    }

    /// <summary>
    /// True only in one dimension, where the reflection in the line is the identity.
    /// </summary>
    public override bool IsNearIdentity(double tolerance = 1e-12d)
    {
        return VSpaceDimensions == 1;
    }

    /// <inheritdoc />
    public override LinFloat64Vector MapBasisVector(int basisIndex)
    {
        Debug.Assert(basisIndex >= 0);

        var s = 2d * ReflectionVector[basisIndex];

        return LinFloat64VectorComposer
            .Create()
            .SetVector(ReflectionVector, s)
            .SubtractTerm(basisIndex, 1d)
            .GetLinVector();
    }

    /// <inheritdoc />
    public override LinFloat64Vector MapVector(LinFloat64Vector vector)
    {
        var s = 2d * vector.ESp(ReflectionVector);

        return LinFloat64VectorComposer
            .Create()
            .SetVector(ReflectionVector, s)
            .SubtractVector(vector)
            .GetLinVector();
    }

    /// <summary>
    /// The inverse of a reflection is the reflection itself.
    /// </summary>
    public LinFloat64VectorReflection GetVectorReflectionInverse()
    {
        return this;
    }

    /// <inheritdoc />
    public override LinFloat64ReflectionBase GetReflectionLinearMapInverse()
    {
        return this;
    }

    /// <summary>
    /// Expresses the map as the hyperplane reflection with normal u followed by the
    /// n axis reflections that make up -I.
    /// </summary>
    public override LinFloat64HyperPlaneNormalReflectionSequence ToHyperPlaneReflectionSequence()
    {
        var sequence = LinFloat64HyperPlaneNormalReflectionSequence.Create(VSpaceDimensions);

        sequence.AppendMap(LinFloat64HyperPlaneNormalReflection.Create(ReflectionVector));

        for (var i = 0; i < VSpaceDimensions; i++)
            sequence.AppendMap(i.ToLinVector());

        return sequence;
    }
}
