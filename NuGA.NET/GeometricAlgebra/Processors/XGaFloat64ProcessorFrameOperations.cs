using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Frames;
using NuGA.NET.Structures.BitManipulation;

namespace NuGA.NET.GeometricAlgebra.Processors
{
    public partial class XGaFloat64Processor
    {
        /// <summary>
        /// Creates the basis vector frame.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The basis vector frame.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64BasisVectorFrame CreateBasisVectorFrame(int vSpaceDimensions)
        {
            return XGaFloat64BasisVectorFrame.Create(
                vSpaceDimensions.GetRange(VectorTerm)
            );
        }

        /// <summary>
        /// Creates the free frame of basis.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The free frame of basis.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64VectorFrame CreateFreeFrameOfBasis(int vSpaceDimensions)
        {
            var vectorsList =
                vSpaceDimensions
                    .GetRange()
                    .Select(index => VectorTerm(index));

            return XGaFloat64VectorFrame.Create(
                XGaFloat64VectorFrameSpecs.CreateUnitBasisSpecs(),
                vectorsList
            );
        }

        /// <summary>
        /// Creates the free frame of scaled basis.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="scalingFactor">The scaling factor.</param>
        /// <returns>The free frame of scaled basis.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64VectorFrame CreateFreeFrameOfScaledBasis(int vSpaceDimensions, double scalingFactor)
        {
            var vectorsList =
                vSpaceDimensions
                    .GetRange()
                    .Select(index => VectorTerm(index, scalingFactor));

            return XGaFloat64VectorFrame.Create(
                XGaFloat64VectorFrameSpecs.CreateScaledBasisSpecs(),
                vectorsList
            );
        }

        /// <summary>
        /// Creates the free frame of simplex.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="scalingFactor">The scaling factor.</param>
        /// <returns>The free frame of simplex.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64VectorFrame CreateFreeFrameOfSimplex(int vSpaceDimensions, double scalingFactor)
        {
            var vSpaceDimensions1 = vSpaceDimensions + 1;

            // Create ones-vector
            var onesVector = VectorSymmetricUnit(vSpaceDimensions1);
            var basisVector = VectorTerm(vSpaceDimensions);

            // Find a rotor that rotates the ones vector into the last basis vector
            var rotor = onesVector.CreatePureRotor(
                basisVector,
                true
            );

            // Create a subspace from the dual of the ones vector
            var hyperSubspace =
                onesVector.Dual(vSpaceDimensions + 1).ToSubspace();

            // Project each basis vectors on the subspace, and then rotate
            // the projected vectors and discard the last component of each vector
            var vectorsList =
                vSpaceDimensions1
                    .GetRange()
                    .Select(index =>
                        rotor.OmMap(
                            hyperSubspace.Project(
                                VectorTerm(index, scalingFactor)
                            )
                        ).GetVectorPart((int i) => i < vSpaceDimensions)
                    );

            return XGaFloat64VectorFrame.Create(
                XGaFloat64VectorFrameSpecs.CreateSimplexSpecs(),
                vectorsList
            );
        }

        /// <summary>
        /// Creates the basis vector frame fixed.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The basis vector frame fixed.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64VectorFrameFixed CreateBasisVectorFrameFixed(int vSpaceDimensions)
        {
            return CreateFreeFrameOfBasis(vSpaceDimensions)
                .CreateFixedFrame();
        }

        /// <summary>
        /// Creates the fixed frame of scaled basis.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="scalingFactor">The scaling factor.</param>
        /// <returns>The fixed frame of scaled basis.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64VectorFrameFixed CreateFixedFrameOfScaledBasis(int vSpaceDimensions, double scalingFactor)
        {
            return CreateFreeFrameOfScaledBasis(vSpaceDimensions, scalingFactor)
                .CreateFixedFrame();
        }

        /// <summary>
        /// Creates the fixed frame of simplex.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <param name="scalingFactor">The scaling factor.</param>
        /// <returns>The fixed frame of simplex.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64VectorFrameFixed CreateFixedFrameOfSimplex(int vSpaceDimensions, double scalingFactor)
        {
            return CreateFreeFrameOfSimplex(vSpaceDimensions, scalingFactor).CreateFixedFrame();
        }

    }
}
