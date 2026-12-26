using NuGA.NET.GeometricAlgebra.Multivectors;

namespace NuGA.NET.GeometricAlgebra.Calculus;

/// <summary>Products with a constant multivector on the left of a jet.</summary>
public static class XGaFloat64MultivectorJetUtils
{
    extension(XGaFloat64Multivector constant)
    {
        /// <summary>The geometric product.</summary>
        public XGaFloat64MultivectorJet Gp(XGaFloat64MultivectorJet x) => x.MapLinear(c => constant.Gp(c));

        /// <summary>The outer product.</summary>
        public XGaFloat64MultivectorJet Op(XGaFloat64MultivectorJet x) => x.MapLinear(c => constant.Op(c));

        /// <summary>The left contraction.</summary>
        public XGaFloat64MultivectorJet Lcp(XGaFloat64MultivectorJet x) => x.MapLinear(c => constant.Lcp(c));

        /// <summary>The right contraction.</summary>
        public XGaFloat64MultivectorJet Rcp(XGaFloat64MultivectorJet x) => x.MapLinear(c => constant.Rcp(c));

        /// <summary>This multivector times a number that has derivatives.</summary>
        public XGaFloat64MultivectorJet Times(Scalars.Float64ScalarJet s) => XGaFloat64MultivectorJet.FromScalar(constant, s);
    }
}
