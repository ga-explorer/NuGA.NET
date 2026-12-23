using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;

namespace NuGA.NET.GeometricAlgebra.Numerical.Bivectors;

/// <summary>
/// Represents a bivector alignment.
/// </summary>
public sealed class XGaFloat64BivectorAlignment
{
    /// <summary>
    /// Represents a result.
    /// </summary>
    public sealed class Result
    {
        /// <summary>
        /// Gets or sets the simple rotor 1.
        /// </summary>
        public XGaFloat64Multivector SimpleRotor1 { get; init; }

        /// <summary>
        /// Gets or sets the simple rotor 2.
        /// </summary>
        public XGaFloat64Multivector SimpleRotor2 { get; init; }

        /// <summary>
        /// Gets or sets the composite rotor.
        /// </summary>
        public XGaFloat64Multivector CompositeRotor { get; init; }
    }
    

    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public static XGaFloat64Processor Processor 
        => XGaFloat64Processor.Euclidean;
    
    /// <summary>
    /// Computes the example.
    /// </summary>
    public static void Example()
    {
        // Define two simple bivectors
        var b1 = CreateSimpleBivector(1, 0, 0, 0, 0, 0); // e12 plane
        var b2 = CreateSimpleBivector(0, 0, 0, 0, 0, 1); // e34 plane
        
        // Compute geodesic rotation
        var result = ComputeGeodesicRotation(b1, b2);
        
        Console.WriteLine("GA R1 Rotor:");
        Console.WriteLine(result.SimpleRotor1.ToString());
        Console.WriteLine();
        Console.WriteLine("GA R2 Rotor:");
        Console.WriteLine(result.SimpleRotor2.ToString());
        Console.WriteLine();
        Console.WriteLine("GA Composite Rotation R = R2*R1:");
        Console.WriteLine(result.CompositeRotor.ToString());
    }

    /// <summary>
    /// Creates the simple bivector.
    /// </summary>
    /// <param name="e12">The Euclidean 12.</param>
    /// <param name="e13">The Euclidean 13.</param>
    /// <param name="e14">The Euclidean 14.</param>
    /// <param name="e23">The Euclidean 23.</param>
    /// <param name="e24">The Euclidean 24.</param>
    /// <param name="e34">The Euclidean 34.</param>
    /// <returns>The simple bivector.</returns>
    public static XGaFloat64Bivector CreateSimpleBivector(double e12, double e13, double e14, double e23, double e24, double e34)
    {
        return Processor.CreateBivectorComposer()
            .SetBivectorTerm(0, 1, e12)  // e12
            .SetBivectorTerm(0, 2, e13)  // e13
            .SetBivectorTerm(0, 3, e14)  // e14
            .SetBivectorTerm(1, 2, e23)  // e23
            .SetBivectorTerm(1, 3, e24)  // e24
            .SetBivectorTerm(2, 3, e34)  // e34
            .GetBivector();
    }
    
    /// <summary>
    /// Computes the shortest rotation taking the direction of a bivector to the direction of
    /// another one, as the product of two commuting simple rotors in orthogonal planes.
    /// </summary>
    /// <param name="b1">The source bivector.</param>
    /// <param name="b2">The target bivector.</param>
    /// <returns>
    /// The rotors. The composite rotor R satisfies R B1 reverse(R) = B2 for unit bivectors.
    /// </returns>
    /// <exception cref="ArgumentException">
    /// Thrown if a bivector is zero or uses more than 4 dimensions, or if no rotation takes one
    /// bivector to the other. This never happens for two simple bivectors.
    /// </exception>
    public static Result ComputeGeodesicRotation(XGaFloat64Bivector b1, XGaFloat64Bivector b2)
    {
        var (plane1, angle1, plane2, angle2) =
            BivectorAlignment4D.GetSimpleRotations(ToArray(b1), ToArray(b2));

        var r1 = CreateSimpleRotor(plane1, angle1);
        var r2 = CreateSimpleRotor(plane2, angle2);

        return new Result
        {
            SimpleRotor1 = r1,
            SimpleRotor2 = r2,
            CompositeRotor = r2.Gp(r1)
        };
    }

    private static double[] ToArray(XGaFloat64Bivector bv)
    {
        if (bv.VSpaceDimensions > 4)
            throw new ArgumentException("Bivector must be in 4D space.");

        return [bv[0, 1], bv[0, 2], bv[0, 3], bv[1, 2], bv[1, 3], bv[2, 3]];
    }

    private static XGaFloat64Multivector CreateSimpleRotor(double[] plane, double angle)
    {
        // Create rotor: R = cos(angle / 2) + sin(angle / 2) P
        var (sinHalfAngle, cosHalfAngle) = Math.SinCos(0.5d * angle);

        return Processor
            .CreateMultivectorComposer()
            .SetScalarTerm(cosHalfAngle)
            .AddMultivectorScaled(
                CreateSimpleBivector(plane[0], plane[1], plane[2], plane[3], plane[4], plane[5]),
                sinHalfAngle
            ).GetMultivector();
    }
}
