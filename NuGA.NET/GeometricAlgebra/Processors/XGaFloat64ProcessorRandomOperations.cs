using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;

namespace NuGA.NET.GeometricAlgebra.Processors
{
    public partial class XGaFloat64Processor
    {
        /// <summary>
        /// Creates the random composer.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The random composer.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64RandomComposer CreateXGaRandomComposer(int vSpaceDimensions)
        {
            return new XGaFloat64RandomComposer(this, vSpaceDimensions);
        }

        /// <summary>
        /// Creates the random composer.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="seed">The seed.</param>
        /// <returns>The random composer.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64RandomComposer CreateXGaRandomComposer(int vSpaceDimensions, int seed)
        {
            return new XGaFloat64RandomComposer(this, vSpaceDimensions, seed);
        }

        /// <summary>
        /// Creates the random composer.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="randomGenerator">The random number generator.</param>
        /// <returns>The random composer.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64RandomComposer CreateXGaRandomComposer(int vSpaceDimensions, Random randomGenerator)
        {
            return new XGaFloat64RandomComposer(this, vSpaceDimensions, randomGenerator);
        }



    }
}
