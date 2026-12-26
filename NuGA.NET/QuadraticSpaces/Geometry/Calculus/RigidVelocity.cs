using MathNet.Numerics.LinearAlgebra.Double;

namespace NuGA.NET.QuadraticSpaces.Geometry.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The map x ↦ s·R·x + t.</summary>
/// <param name="Rotation">The orthogonal matrix R. Its determinant is −1 for an odd versor.</param>
/// <param name="Translation">The vector t.</param>
/// <param name="ScalingFactor">The scaling factor s.</param>
public sealed record EuclideanMotion(RealMatrix Rotation, RealVector Translation, double ScalingFactor = 1)
{
    /// <summary>The image of a point.</summary>
    public RealVector MapPoint(RealVector point) => ScalingFactor * (Rotation * point) + Translation;
}

/// <summary>The velocity of a moving body: the velocity field v(x) = a + Ω·x + λ·x.</summary>
/// <remarks>
/// In three dimensions the field with λ = 0 is a screw, and <see cref="AngularVelocity"/>, <see cref="AxisPoint"/> and
/// <see cref="Pitch"/> describe it.
/// </remarks>
public sealed class RigidVelocity
{
    /// <summary>Creates a velocity from its parts.</summary>
    /// <param name="linear">The velocity a of the point at the origin.</param>
    /// <param name="angular">The skew-symmetric matrix Ω.</param>
    /// <param name="scale">The relative rate λ of the lengths.</param>
    public RigidVelocity(RealVector linear, RealMatrix angular, double scale = 0)
    {
        if (angular.RowCount != linear.Count || angular.ColumnCount != linear.Count)
            throw new ArgumentException("The angular part must be a square matrix of the size of the linear part.");

        Linear = linear;
        Angular = angular;
        Scale = scale;
    }

    /// <summary>The velocity a of the point at the origin.</summary>
    public RealVector Linear { get; }

    /// <summary>The skew-symmetric matrix Ω.</summary>
    public RealMatrix Angular { get; }

    /// <summary>The relative rate λ of the lengths.</summary>
    public double Scale { get; }

    /// <summary>The dimension of the Euclidean space.</summary>
    public int Dimensions => Linear.Count;

    /// <summary>The velocity of the point of the body that is at this position now.</summary>
    public RealVector At(RealVector point) => Linear + Angular * point + Scale * point;

    /// <summary>√(½ Σ Ωᵢⱼ²). In two and three dimensions this is the usual angular speed.</summary>
    public double AngularSpeed => Angular.FrobeniusNorm() / Math.Sqrt(2);

    /// <summary>The vector ω with Ω·x = ω × x, in three dimensions.</summary>
    public RealVector AngularVelocity
    {
        get
        {
            Require3D();

            return DenseVector.OfArray([Angular[2, 1], Angular[0, 2], Angular[1, 0]]);
        }
    }

    /// <summary>The advance along the screw axis for each radian, ω·a / |ω|². It is infinite for a translation.</summary>
    public double Pitch
    {
        get
        {
            var w = AngularVelocity;
            var s = w.DotProduct(w);
            if (s > 0) return w.DotProduct(Linear) / s;

            return Linear.InfinityNorm() > 0 ? double.PositiveInfinity : 0;
        }
    }

    /// <summary>The point of the screw axis nearest to the origin, ω × a / |ω|².</summary>
    /// <exception cref="InvalidOperationException">The velocity is a translation, which has no axis.</exception>
    public RealVector AxisPoint
    {
        get
        {
            var w = AngularVelocity;
            var s = w.DotProduct(w);
            if (!(s > 0))
                throw new InvalidOperationException("A translation has no screw axis at a finite position.");

            return Motions.Cross(w, Linear) / s;
        }
    }

    /// <summary>The same velocity in the coordinates of the body, whose position is x ↦ s·R·x + t.</summary>
    public RigidVelocity InBody(EuclideanMotion position) => new(
        position.Rotation.TransposeThisAndMultiply(At(position.Translation)) / position.ScalingFactor,
        position.Rotation.TransposeThisAndMultiply(Angular * position.Rotation),
        Scale
    );

    private void Require3D()
    {
        if (Dimensions != 3)
            throw new InvalidOperationException("This quantity is defined in three dimensions only.");
    }
}
