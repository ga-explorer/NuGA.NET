namespace NuGA.NET.QuadraticSpaces.Geometry;

/// <summary>The kind of a conformal blade.</summary>
public enum CGaBladeKind
{
    /// <summary>The blade was not classified.</summary>
    Undefined,
    /// <summary>A free direction, without a position.</summary>
    Direction,
    /// <summary>A point with an attitude, a round of radius 0.</summary>
    Tangent,
    /// <summary>A point, line, plane or higher flat, extended to infinity.</summary>
    Flat,
    /// <summary>A sphere, circle or point pair, real or imaginary.</summary>
    Round
}