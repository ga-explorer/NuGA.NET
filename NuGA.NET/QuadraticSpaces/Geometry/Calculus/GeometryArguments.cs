using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.Scalars;

namespace NuGA.NET.QuadraticSpaces.Geometry.Calculus;

using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;
using EuclideanVectorTangent = VectorTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;
using EuclideanSubspaceTangent = SubspaceTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;

/// <summary>An argument of a geometric space with or without rates.</summary>
internal interface IGeometryArgument
{
    /// <summary>The number of directions, or 0 for a constant.</summary>
    int Count { get; }
}

/// <summary>
/// A point or a direction of the Euclidean space, with or without rates. Vectors, arrays and vectors with rates convert to it.
/// </summary>
public readonly struct VectorArgument : IGeometryArgument
{
    private VectorArgument(RealVector value, RealVector[]? rates)
    {
        ArgumentNullException.ThrowIfNull(value);

        Value = value;
        Rates = rates;
    }

    /// <summary>The vector.</summary>
    public RealVector Value { get; }

    internal RealVector[]? Rates { get; }

    int IGeometryArgument.Count => Rates?.Length ?? 0;

    internal LinFloat64Vector2D Value2D => Value.Count == 2
        ? LinFloat64Vector2D.Create(Value[0], Value[1])
        : throw new ArgumentException("The vector must have 2 components.");

    internal LinFloat64Vector3D Value3D => Value.Count == 3
        ? LinFloat64Vector3D.Create(Value[0], Value[1], Value[2])
        : throw new ArgumentException("The vector must have 3 components.");

    /// <summary>A constant vector.</summary>
    public static implicit operator VectorArgument(RealVector x) => new(x, null);

    /// <summary>A constant vector.</summary>
    public static implicit operator VectorArgument(double[] x) => new(DenseVector.OfArray(x), null);

    /// <summary>A vector with rates.</summary>
    public static implicit operator VectorArgument(EuclideanVectorTangent x) => new(x.Value, x.D);
}

/// <summary>A number or an angle in radians, with or without rates. Numbers, angles and numbers with rates convert to it.</summary>
public readonly struct ScalarArgument : IGeometryArgument
{
    private ScalarArgument(double value, double[]? rates)
    {
        Value = value;
        Rates = rates;
    }

    /// <summary>The number.</summary>
    public double Value { get; }

    internal double[]? Rates { get; }

    int IGeometryArgument.Count => Rates?.Length ?? 0;

    internal LinFloat64PolarAngle Angle => Value.RadiansToPolarAngle();

    /// <summary>A constant number.</summary>
    public static implicit operator ScalarArgument(double x) => new(x, null);

    /// <summary>A constant angle.</summary>
    public static implicit operator ScalarArgument(LinFloat64PolarAngle x) => new(x.RadiansValue, null);

    /// <summary>A number with rates.</summary>
    public static implicit operator ScalarArgument(Float64ScalarJet x)
        => x.Truncation.Order != 1
            ? throw new ArgumentException("A geometric space needs numbers with first derivatives only.")
            : new ScalarArgument(x.Value, x.Coefficients.Skip(1).ToArray());
}

/// <summary>A blade with or without rates. Blades and blades with rates convert to it.</summary>
public readonly struct SubspaceArgument<TSubspace, TBivector, TSimilitude> : IGeometryArgument
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    private SubspaceArgument(TSubspace value, SubspaceTangent<TSubspace, TBivector, TSimilitude>? tangent)
    {
        ArgumentNullException.ThrowIfNull(value);

        Value = value;
        Tangent = tangent;
    }

    /// <summary>The blade.</summary>
    public TSubspace Value { get; }

    internal SubspaceTangent<TSubspace, TBivector, TSimilitude>? Tangent { get; }

    int IGeometryArgument.Count => Tangent?.Count ?? 0;

    /// <summary>A constant blade.</summary>
    public static implicit operator SubspaceArgument<TSubspace, TBivector, TSimilitude>(TSubspace x) => new(x, null);

    /// <summary>A blade with rates.</summary>
    public static implicit operator SubspaceArgument<TSubspace, TBivector, TSimilitude>(
        SubspaceTangent<TSubspace, TBivector, TSimilitude> x) => new(x.Value, x);
}
