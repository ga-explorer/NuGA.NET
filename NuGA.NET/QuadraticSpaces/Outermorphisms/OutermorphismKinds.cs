namespace NuGA.NET.QuadraticSpaces.Outermorphisms;

/// <summary>
/// The properties of a map that <see cref="Outermorphism{TInSpace,TOutSpace}.Classify"/> finds. The methods with similar names explain
/// them.
/// </summary>
[Flags]
public enum OutermorphismKinds
{
    /// <summary>None of the properties.</summary>
    None = 0,

    /// <summary>Every vector maps to 0.</summary>
    Zero = 1,

    /// <summary>Only 0 maps to 0.</summary>
    Injective = 1 << 1,

    /// <summary>The images fill the output space.</summary>
    Surjective = 1 << 2,

    /// <summary>The map has an inverse.</summary>
    Invertible = 1 << 3,

    /// <summary>The map is invertible, and both spaces have the same metric matrix.</summary>
    Automorphism = 1 << 4,

    /// <summary>The determinant is positive.</summary>
    OrientationPreserving = 1 << 5,

    /// <summary>The map keeps all inner products up to a common positive factor.</summary>
    Similarity = 1 << 6,

    /// <summary>The map keeps all inner products.</summary>
    Isometry = 1 << 7,

    /// <summary>There is a similitude with the same matrix.</summary>
    Similitude = 1 << 8,

    /// <summary>An isometry of a space with the determinant 1.</summary>
    Rotation = 1 << 9,

    /// <summary>The map is x ↦ c·x.</summary>
    Scaling = 1 << 10,

    /// <summary>The map is x ↦ x.</summary>
    Identity = 1 << 11,

    /// <summary>f(f(x)) = f(x).</summary>
    Projection = 1 << 12,

    /// <summary>A projection along the directions that are orthogonal to its image.</summary>
    OrthogonalProjection = 1 << 13,

    /// <summary>f(f(x)) = x.</summary>
    Involution = 1 << 14,

    /// <summary>f(x)·y = x·f(y).</summary>
    SelfAdjoint = 1 << 15,

    /// <summary>f(x)·y = −x·f(y).</summary>
    SkewAdjoint = 1 << 16,

    /// <summary>The map commutes with its adjoint.</summary>
    Normal = 1 << 17
}
