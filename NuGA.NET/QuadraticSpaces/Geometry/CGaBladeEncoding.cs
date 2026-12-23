namespace NuGA.NET.QuadraticSpaces.Geometry;

/// <summary>How a blade represents a geometric element.</summary>
public enum CGaBladeEncoding
{
    /// <summary>The OPNS or the IPNS form, not specified.</summary>
    OpnsOrIpns,
    /// <summary>A blade of the Euclidean algebra.</summary>
    VGa,
    /// <summary>A blade of the homogeneous algebra.</summary>
    HGa,
    /// <summary>A blade of the projective algebra.</summary>
    PGa,
    /// <summary>Outer product null space: a point X lies on the element A when X ∧ A = 0.</summary>
    Opns,
    /// <summary>Inner product null space: a point X lies on the element A when X · A = 0.</summary>
    Ipns
}