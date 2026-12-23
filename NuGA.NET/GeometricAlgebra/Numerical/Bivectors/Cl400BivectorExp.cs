using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Numerical.Bivectors
{
    /// <summary>
    /// Efficient bivector exponential for Cl(4,0,0)
    /// Uses self-dual / anti-self-dual decomposition into two quaternions
    /// </summary>
    public static class Cl400BivectorExp
    {
        private static readonly XGaFloat64EuclideanProcessor Processor = 
            XGaFloat64Processor.Euclidean;


        // Hodge dual map: ⋆(e_ij) = ± e_kl where {i,j,k,l} = {1,2,3,4}
        // ⋆e12 = e34, ⋆e13 = -e24, ⋆e14 = e23
        // ⋆e23 = e14, ⋆e24 = -e13, ⋆e34 = e12
        //private static readonly int[] DualMapIndex = { 5, 4, 3, 2, 1, 0 }; // index in BladeIndices
        //private static readonly double[] DualSigns = { 1, -1, 1, 1, -1, 1 }; // ⋆e12 = +e34, ⋆e13 = -e24, etc.

        /// <summary>
        /// Compute exp(B) for a bivector in Cl(4,0,0)
        /// Uses self-dual decomposition: B = B⁺ + B⁻, then exp(B) = exp(B⁺)exp(B⁻)
        /// Each exp(B±) is a rotor like a quaternion
        /// </summary>
        public static XGaFloat64Multivector Exp(this XGaFloat64Bivector bv)
        {
            if (bv.VSpaceDimensions > 4)
                throw new ArgumentException("Bivector must be in 4D space.");

            // The self-dual part of B is on the basis (e12 + e34, e13 - e24, e14 + e23), and the
            // anti-self-dual part is on the basis (e12 - e34, e13 + e24, e14 - e23)
            var p1 = bv[0, 1] + bv[2, 3];
            var p2 = bv[0, 2] - bv[1, 3];
            var p3 = bv[0, 3] + bv[1, 2];

            var m1 = bv[0, 1] - bv[2, 3];
            var m2 = bv[0, 2] + bv[1, 3];
            var m3 = bv[0, 3] - bv[1, 2];

            // The two parts commute, and the exponential of each one is, up to an idempotent
            // factor (1 -/+ e1234) / 2, that of a quaternion with the angles p and m
            var p = Float64Utils.Hypot(p1, p2, p3);
            var m = Float64Utils.Hypot(m1, m2, m3);

            var sp = p == 0d ? 0.5d : 0.5d * Math.Sin(p) / p;
            var sm = m == 0d ? 0.5d : 0.5d * Math.Sin(m) / m;

            var scalar = Math.Cos(0.5d * (p + m)) * Math.Cos(0.5d * (p - m));
            var scalar1234 = Math.Sin(0.5d * (p + m)) * Math.Sin(0.5d * (p - m));

            return Processor
                .CreateMultivectorComposer()
                .SetScalarTerm(scalar)
                .SetBivectorTerm(0, 1, sp * p1 + sm * m1)
                .SetBivectorTerm(0, 2, sp * p2 + sm * m2)
                .SetBivectorTerm(0, 3, sp * p3 + sm * m3)
                .SetBivectorTerm(1, 2, sp * p3 - sm * m3)
                .SetBivectorTerm(1, 3, sm * m2 - sp * p2)
                .SetBivectorTerm(2, 3, sp * p1 - sm * m1)
                .SetTerm((IndexSet)15, scalar1234)
                .GetMultivector();
        }

        /// <summary>
        /// Compute B^p for integer p
        /// </summary>
        public static XGaFloat64Multivector Power(this XGaFloat64Bivector bv, int p)
        {
            if (p < 0) throw new ArgumentException("Negative powers not supported");

            return bv.IntPower(p);
        }
    }
}