using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.LinearMaps;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Multivectors
{
    public abstract partial class XGaFloat64Multivector
    {
        /// <summary>
        /// Computes the left outer (wedge) product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap LeftOpMap()
        {
            return Processor.UnilinearMap(
                id => Op(Processor.KVectorTerm(id))
            );
        }
        
        /// <summary>
        /// Computes the right outer (wedge) product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap RightOpMap()
        {
            return Processor.UnilinearMap(
                id => Processor.KVectorTerm(id).Op(this)
            );
        }

        /// <summary>
        /// Computes the left op map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> LeftOpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return LeftOpMap().GetMultivectorMapMatrix(size, size);
        }
        
        /// <summary>
        /// Computes the right op map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> RightOpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return RightOpMap().GetMultivectorMapMatrix(size, size);
        }
        
        
        /// <summary>
        /// Computes the left Euclidean left contraction map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap LeftELcpMap()
        {
            return Processor.UnilinearMap(
                id => ELcp(Processor.KVectorTerm(id))
            );
        }
        
        /// <summary>
        /// Computes the right Euclidean left contraction map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap RightELcpMap()
        {
            return Processor.UnilinearMap(
                id => Processor.KVectorTerm(id).ELcp(this)
            );
        }

        /// <summary>
        /// Computes the left Euclidean left contraction map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> LeftELcpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return LeftELcpMap().GetMultivectorMapMatrix(size, size);
        }
        
        /// <summary>
        /// Computes the right Euclidean left contraction map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> RightELcpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return RightELcpMap().GetMultivectorMapMatrix(size, size);
        }


        /// <summary>
        /// Computes the left left contraction map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap LeftLcpMap()
        {
            return Processor.UnilinearMap(
                id => Lcp(Processor.KVectorTerm(id))
            );
        }
        
        /// <summary>
        /// Computes the right left contraction map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap RightLcpMap()
        {
            return Processor.UnilinearMap(
                id => Processor.KVectorTerm(id).Lcp(this)
            );
        }

        /// <summary>
        /// Computes the left lcp map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> LeftLcpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return LeftLcpMap().GetMultivectorMapMatrix(size, size);
        }
        
        /// <summary>
        /// Computes the right lcp map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> RightLcpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return RightLcpMap().GetMultivectorMapMatrix(size, size);
        }


        /// <summary>
        /// Computes the left Euclidean right contraction map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap LeftERcpMap()
        {
            return Processor.UnilinearMap(
                id => ERcp(Processor.KVectorTerm(id))
            );
        }
        
        /// <summary>
        /// Computes the right Euclidean right contraction map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap RightERcpMap()
        {
            return Processor.UnilinearMap(
                id => Processor.KVectorTerm(id).ERcp(this)
            );
        }

        /// <summary>
        /// Computes the left Euclidean right contraction map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> LeftERcpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return LeftERcpMap().GetMultivectorMapMatrix(size, size);
        }
        
        /// <summary>
        /// Computes the right Euclidean right contraction map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> RightERcpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return RightERcpMap().GetMultivectorMapMatrix(size, size);
        }


        /// <summary>
        /// Computes the left right contraction map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap LeftRcpMap()
        {
            return Processor.UnilinearMap(
                id => Rcp(Processor.KVectorTerm(id))
            );
        }
        
        /// <summary>
        /// Computes the right right contraction map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap RightRcpMap()
        {
            return Processor.UnilinearMap(
                id => Processor.KVectorTerm(id).Rcp(this)
            );
        }

        /// <summary>
        /// Computes the left rcp map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> LeftRcpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return LeftRcpMap().GetMultivectorMapMatrix(size, size);
        }
        
        /// <summary>
        /// Computes the right rcp map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> RightRcpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return RightRcpMap().GetMultivectorMapMatrix(size, size);
        }


        /// <summary>
        /// Computes the left Euclidean fat-dot product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap LeftEFdpMap()
        {
            return Processor.UnilinearMap(
                id => EFdp(Processor.KVectorTerm(id))
            );
        }
        
        /// <summary>
        /// Computes the right Euclidean fat-dot product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap RightEFdpMap()
        {
            return Processor.UnilinearMap(
                id => Processor.KVectorTerm(id).EFdp(this)
            );
        }

        /// <summary>
        /// Computes the left Euclidean fat-dot product map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> LeftEFdpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return LeftEFdpMap().GetMultivectorMapMatrix(size, size);
        }
        
        /// <summary>
        /// Computes the right Euclidean fat-dot product map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> RightEFdpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return RightEFdpMap().GetMultivectorMapMatrix(size, size);
        }


        /// <summary>
        /// Computes the left fat-dot product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap LeftFdpMap()
        {
            return Processor.UnilinearMap(
                id => Fdp(Processor.KVectorTerm(id))
            );
        }
        
        /// <summary>
        /// Computes the right fat-dot product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap RightFdpMap()
        {
            return Processor.UnilinearMap(
                id => Processor.KVectorTerm(id).Fdp(this)
            );
        }

        /// <summary>
        /// Computes the left fdp map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> LeftFdpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return LeftFdpMap().GetMultivectorMapMatrix(size, size);
        }
        
        /// <summary>
        /// Computes the right fdp map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> RightFdpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return RightFdpMap().GetMultivectorMapMatrix(size, size);
        }


        /// <summary>
        /// Computes the left Euclidean geometric product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap LeftEGpMap()
        {
            return Processor.UnilinearMap(
                id => EGp(Processor.KVectorTerm(id))
            );
        }
        
        /// <summary>
        /// Computes the right Euclidean geometric product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap RightEGpMap()
        {
            return Processor.UnilinearMap(
                id => Processor.KVectorTerm(id).EGp(this)
            );
        }

        /// <summary>
        /// Computes the left Euclidean geometric product map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> LeftEGpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return LeftEGpMap().GetMultivectorMapMatrix(size, size);
        }
        
        /// <summary>
        /// Computes the right Euclidean geometric product map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> RightEGpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return RightEGpMap().GetMultivectorMapMatrix(size, size);
        }


        /// <summary>
        /// Computes the left geometric product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap LeftGpMap()
        {
            return Processor.UnilinearMap(
                id => Gp(Processor.KVectorTerm(id))
            );
        }
        
        /// <summary>
        /// Computes the right geometric product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap RightGpMap()
        {
            return Processor.UnilinearMap(
                id => Processor.KVectorTerm(id).Gp(this)
            );
        }

        /// <summary>
        /// Computes the left gp map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> LeftGpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return LeftGpMap().GetMultivectorMapMatrix(size, size);
        }
        
        /// <summary>
        /// Computes the right gp map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> RightGpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return RightGpMap().GetMultivectorMapMatrix(size, size);
        }


        /// <summary>
        /// Computes the left Euclidean commutator product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap LeftECpMap()
        {
            return Processor.UnilinearMap(
                id => ECp(Processor.KVectorTerm(id))
            );
        }
        
        /// <summary>
        /// Computes the right Euclidean commutator product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap RightECpMap()
        {
            return Processor.UnilinearMap(
                id => Processor.KVectorTerm(id).ECp(this)
            );
        }
        
        /// <summary>
        /// Computes the left Euclidean commutator product map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> LeftECpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return LeftECpMap().GetMultivectorMapMatrix(size, size);
        }
        
        /// <summary>
        /// Computes the right Euclidean commutator product map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> RightECpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return RightECpMap().GetMultivectorMapMatrix(size, size);
        }


        /// <summary>
        /// Computes the left commutator product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap LeftCpMap()
        {
            return Processor.UnilinearMap(
                id => Cp(Processor.KVectorTerm(id))
            );
        }
        
        /// <summary>
        /// Computes the right commutator product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap RightCpMap()
        {
            return Processor.UnilinearMap(
                id => Processor.KVectorTerm(id).Cp(this)
            );
        }
        
        /// <summary>
        /// Computes the left cp map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> LeftCpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return LeftCpMap().GetMultivectorMapMatrix(size, size);
        }
        
        /// <summary>
        /// Computes the right cp map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> RightCpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return RightCpMap().GetMultivectorMapMatrix(size, size);
        }


        /// <summary>
        /// Computes the left Euclidean anti-commutator product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap LeftEAcpMap()
        {
            return Processor.UnilinearMap(
                id => EAcp(Processor.KVectorTerm(id))
            );
        }
        
        /// <summary>
        /// Computes the right Euclidean anti-commutator product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap RightEAcpMap()
        {
            return Processor.UnilinearMap(
                id => Processor.KVectorTerm(id).EAcp(this)
            );
        }
        
        /// <summary>
        /// Computes the left Euclidean anti-commutator product map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> LeftEAcpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return LeftEAcpMap().GetMultivectorMapMatrix(size, size);
        }
        
        /// <summary>
        /// Computes the right Euclidean anti-commutator product map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> RightEAcpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return RightEAcpMap().GetMultivectorMapMatrix(size, size);
        }


        /// <summary>
        /// Computes the left anti-commutator product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap LeftAcpMap()
        {
            return Processor.UnilinearMap(
                id => Acp(Processor.KVectorTerm(id))
            );
        }
        
        /// <summary>
        /// Computes the right anti-commutator product map.
        /// </summary>
        /// <returns>The resulting computed unilinear map.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64ComputedUnilinearMap RightAcpMap()
        {
            return Processor.UnilinearMap(
                id => Processor.KVectorTerm(id).Acp(this)
            );
        }
        
        /// <summary>
        /// Computes the left acp map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> LeftAcpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return LeftAcpMap().GetMultivectorMapMatrix(size, size);
        }
        
        /// <summary>
        /// Computes the right acp map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> RightAcpMapMatrix(int vSpaceDimensions)
        {
            if (vSpaceDimensions < VSpaceDimensions || vSpaceDimensions > 12)
                throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

            var size = 1 << vSpaceDimensions;

            return RightAcpMap().GetMultivectorMapMatrix(size, size);
        }


        /// <summary>
        /// Determines whether this object is Euclidean rotor.
        /// </summary>
        /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool IsEuclideanRotor()
        {
            return IsEven() && (EGp(Reverse()) - 1d).IsZero;
        }


        /// <summary>
        /// Create a pure rotor from its scalar and bivector parts
        /// </summary>
        /// <returns>The Euclidean pure rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureRotor ToEuclideanPureRotor()
        {
            return XGaFloat64PureRotor.Create(
                GetScalarPart().ScalarValue,
                GetBivectorPart()
            );
        }

        /// <summary>
        /// Create a pure rotor from its scalar and bivector parts
        /// </summary>
        /// <returns>The Euclidean pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor ToEuclideanPureScalingRotor()
        {
            return XGaFloat64PureScalingRotor.Create(this);
        }

        ///// <summary>
        ///// Create a pure Euclidean rotor that rotates the given source basis vector
        ///// into the target vector
        ///// </summary>
        ///// <param name="sourceBasisVectorIndex"></param>
        ///// <param name="assumeUnitVector"></param>
        ///// <returns></returns>
        //public XGaFloat64PureScalingRotor CreatePureScalingRotorFromBasisVector(int sourceBasisVectorIndex, bool assumeUnitVector = false)
        //{
        //    var processor = Metric;
        //    var k = sourceBasisVectorIndex;

        //    var v =
        //        assumeUnitVector
        //            ? this
        //            : Divide(ENorm());

        //    var ek = processor.BasisVector(k).ToKVector();

        //    var vk = v.Scalar(k);
        //    var vk1 = 1 + vk;

        //    return XGaFloat64PureScalingRotor.Create(
        //        (vk1 / 2).Sqrt() + v.Op(ek) / (2 * vk1).Sqrt()
        //    );
        //}

        /// <summary>
        /// Create a pure Euclidean rotor that rotates the given source basis vector
        /// into the target vector
        /// </summary>
        /// <param name="sourceBasisVectorIndex">The source basis vector index.</param>
        /// <param name="assumeUnitVector">The assume unit vector.</param>
        /// <returns>The pure scaling rotor from basis vector.</returns>
        public XGaFloat64PureScalingRotor CreatePureScalingRotorFromBasisVector(int sourceBasisVectorIndex, bool assumeUnitVector = false)
        {
            var processor = Metric;
            var k = sourceBasisVectorIndex;
            var vNorm =
                assumeUnitVector
                    ? 1d
                    : EMagnitude();

            var v =
                assumeUnitVector
                    ? this
                    : this / vNorm;

            var ek = processor.BasisVector(k).ToKVector();

            var vk = v.Scalar(k);
            var vk1 = 1 + vk;

            return XGaFloat64PureScalingRotor.Create(
                (vNorm * vk1 / 2).Sqrt() + v.Op(ek) * (vNorm / (vk1 * 2)).Sqrt()
            );
        }

    }

    public sealed partial class XGaFloat64Vector
    {
        /// <summary>
        /// Converts this object to a diagonal automorphism.
        /// </summary>
        /// <returns>The diagonal automorphism.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64DiagonalOutermorphism ToDiagonalAutomorphism()
        {
            return new XGaFloat64DiagonalOutermorphism(this);
        }
    }

    public sealed partial class XGaFloat64Bivector
    {
        /// <summary>
        /// Computes the left Euclidean commutator product bivector map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> LeftECpBivectorMapMatrix(int vSpaceDimensions)
        {
            return LeftECpMap().GetBivectorToBivectorMapMatrix(vSpaceDimensions);
        }
        
        /// <summary>
        /// Computes the right Euclidean commutator product bivector map matrix.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting matrix.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public Matrix<double> RightECpBivectorMapMatrix(int vSpaceDimensions)
        {
            return RightECpMap().GetBivectorToBivectorMapMatrix(vSpaceDimensions);
        }


        /// <summary>
        /// Create a pure rotor from a 2-blade, the signature of the blade
        /// is computed automatically using the given processor which must
        /// be of numerical type
        /// </summary>
        /// <returns>The resulting pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor ExpToPureScalingRotor()
        {
            return XGaFloat64PureScalingRotor.Create(BladeExp());
        }

        /// <summary>
        /// Create a pure rotor from a 2-blade, the signature of the blade
        /// is given by the user
        /// </summary>
        /// <param name="bladeSignatureSign">The blade signature sign.</param>
        /// <returns>The resulting pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor ExpToPureScalingRotor(IntegerSign bladeSignatureSign)
        {
            return XGaFloat64PureScalingRotor.Create(BladeExp(bladeSignatureSign));
        }

        /// <summary>
        /// Create a simple rotor from an angle and a 2-blade
        /// </summary>
        /// <param name="rotationAngle">The rotation angle.</param>
        /// <returns>The Euclidean pure rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureRotor ToEuclideanPureRotor(LinFloat64PolarAngle rotationAngle)
        {
            var (cosHalfAngle, sinHalfAngle) = 
                rotationAngle.HalfPolarAngle();

            var rotationBladeScalar =
                sinHalfAngle / (-ESpSquared()).Sqrt();

            return XGaFloat64PureRotor.Create(
                cosHalfAngle,
                rotationBladeScalar * this
            );
        }

        /// <summary>
        /// Create a simple rotor from an angle and a 2-blade
        /// </summary>
        /// <param name="rotationAngle">The rotation angle.</param>
        /// <returns>The Euclidean pure scaling rotor.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64PureScalingRotor ToEuclideanPureScalingRotor(ILinFloat64Angle rotationAngle)
        {
            var (sinHalfAngle, cosHalfAngle) =
                (0.5d * rotationAngle.RadiansValue).SinCos();

            var bivectorPart =
                sinHalfAngle / (-ESpSquared()).Sqrt() * this;

            return XGaFloat64PureScalingRotor.Create(
                cosHalfAngle + bivectorPart,
                cosHalfAngle - bivectorPart
            );
        }

    }
}
