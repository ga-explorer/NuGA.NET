using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Basis;

/// <summary>
/// Represents a basis vector pair 3-D.
/// </summary>
public readonly record struct LinBasisVectorPair3D :
    IPair<LinBasisVector>
{
    /// <summary>
    /// Gets the px py.
    /// </summary>
    public static LinBasisVectorPair3D PxPy { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Px,
            LinBasisVector.Py
        );

    /// <summary>
    /// Gets the px ny.
    /// </summary>
    public static LinBasisVectorPair3D PxNy { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Px,
            LinBasisVector.Ny
        );

    /// <summary>
    /// Gets the nx py.
    /// </summary>
    public static LinBasisVectorPair3D NxPy { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Nx,
            LinBasisVector.Py
        );

    /// <summary>
    /// Gets the nx ny.
    /// </summary>
    public static LinBasisVectorPair3D NxNy { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Nx,
            LinBasisVector.Ny
        );


    /// <summary>
    /// Gets the py px.
    /// </summary>
    public static LinBasisVectorPair3D PyPx { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Py,
            LinBasisVector.Px
        );

    /// <summary>
    /// Gets the py nx.
    /// </summary>
    public static LinBasisVectorPair3D PyNx { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Py,
            LinBasisVector.Nx
        );

    /// <summary>
    /// Gets the ny px.
    /// </summary>
    public static LinBasisVectorPair3D NyPx { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Ny,
            LinBasisVector.Px
        );

    /// <summary>
    /// Gets the ny nx.
    /// </summary>
    public static LinBasisVectorPair3D NyNx { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Ny,
            LinBasisVector.Nx
        );


    /// <summary>
    /// Gets the px pz.
    /// </summary>
    public static LinBasisVectorPair3D PxPz { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Px,
            LinBasisVector.Pz
        );

    /// <summary>
    /// Gets the px nz.
    /// </summary>
    public static LinBasisVectorPair3D PxNz { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Px,
            LinBasisVector.Nz
        );

    /// <summary>
    /// Gets the nx pz.
    /// </summary>
    public static LinBasisVectorPair3D NxPz { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Nx,
            LinBasisVector.Pz
        );

    /// <summary>
    /// Gets the nx nz.
    /// </summary>
    public static LinBasisVectorPair3D NxNz { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Nx,
            LinBasisVector.Nz
        );


    /// <summary>
    /// Gets the pz px.
    /// </summary>
    public static LinBasisVectorPair3D PzPx { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Pz,
            LinBasisVector.Px
        );

    /// <summary>
    /// Gets the pz nx.
    /// </summary>
    public static LinBasisVectorPair3D PzNx { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Pz,
            LinBasisVector.Nx
        );

    /// <summary>
    /// Gets the nz px.
    /// </summary>
    public static LinBasisVectorPair3D NzPx { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Nz,
            LinBasisVector.Px
        );

    /// <summary>
    /// Gets the nz nx.
    /// </summary>
    public static LinBasisVectorPair3D NzNx { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Nz,
            LinBasisVector.Nx
        );


    /// <summary>
    /// Gets the py pz.
    /// </summary>
    public static LinBasisVectorPair3D PyPz { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Py,
            LinBasisVector.Pz
        );

    /// <summary>
    /// Gets the py nz.
    /// </summary>
    public static LinBasisVectorPair3D PyNz { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Py,
            LinBasisVector.Nz
        );

    /// <summary>
    /// Gets the ny pz.
    /// </summary>
    public static LinBasisVectorPair3D NyPz { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Ny,
            LinBasisVector.Pz
        );

    /// <summary>
    /// Gets the ny nz.
    /// </summary>
    public static LinBasisVectorPair3D NyNz { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Ny,
            LinBasisVector.Nz
        );


    /// <summary>
    /// Gets the pz py.
    /// </summary>
    public static LinBasisVectorPair3D PzPy { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Pz,
            LinBasisVector.Py
        );

    /// <summary>
    /// Gets the pz ny.
    /// </summary>
    public static LinBasisVectorPair3D PzNy { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Pz,
            LinBasisVector.Ny
        );

    /// <summary>
    /// Gets the nz py.
    /// </summary>
    public static LinBasisVectorPair3D NzPy { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Nz,
            LinBasisVector.Py
        );

    /// <summary>
    /// Gets the nz ny.
    /// </summary>
    public static LinBasisVectorPair3D NzNy { get; }
        = new LinBasisVectorPair3D(
            LinBasisVector.Nz,
            LinBasisVector.Ny
        );

    /// <summary>
    /// Creates a basis vector pair 3-D.
    /// </summary>
    /// <param name="basisVector1">The first basis vector.</param>
    /// <param name="basisVector2">The second basis vector.</param>
    /// <returns>The result.</returns>
    public static LinBasisVectorPair3D Create(LinBasisVector basisVector1, LinBasisVector basisVector2)
    {
        if (basisVector1 == LinBasisVector.Px)
        {
            if (basisVector2 == LinBasisVector.Py) return PxPy;
            if (basisVector2 == LinBasisVector.Pz) return PxPz;
            if (basisVector2 == LinBasisVector.Ny) return PxNy;
            if (basisVector2 == LinBasisVector.Nz) return PxNz;

            throw new InvalidOperationException();
        }

        if (basisVector1 == LinBasisVector.Py)
        {
            if (basisVector2 == LinBasisVector.Px) return PyPx;
            if (basisVector2 == LinBasisVector.Pz) return PyPz;
            if (basisVector2 == LinBasisVector.Nx) return PyNx;
            if (basisVector2 == LinBasisVector.Nz) return PyNz;

            throw new InvalidOperationException();
        }

        if (basisVector1 == LinBasisVector.Pz)
        {
            if (basisVector2 == LinBasisVector.Px) return PzPx;
            if (basisVector2 == LinBasisVector.Py) return PzPy;
            if (basisVector2 == LinBasisVector.Nx) return PzNx;
            if (basisVector2 == LinBasisVector.Ny) return PzNy;

            throw new InvalidOperationException();
        }

        if (basisVector1 == LinBasisVector.Nx)
        {
            if (basisVector2 == LinBasisVector.Py) return NxPy;
            if (basisVector2 == LinBasisVector.Pz) return NxPz;
            if (basisVector2 == LinBasisVector.Ny) return NxNy;
            if (basisVector2 == LinBasisVector.Nz) return NxNz;

            throw new InvalidOperationException();
        }

        if (basisVector1 == LinBasisVector.Ny)
        {
            if (basisVector2 == LinBasisVector.Px) return NyPx;
            if (basisVector2 == LinBasisVector.Pz) return NyPz;
            if (basisVector2 == LinBasisVector.Nx) return NyNx;
            if (basisVector2 == LinBasisVector.Nz) return NyNz;

            throw new InvalidOperationException();
        }

        if (basisVector1 == LinBasisVector.Nz)
        {
            if (basisVector2 == LinBasisVector.Px) return NzPx;
            if (basisVector2 == LinBasisVector.Py) return NzPy;
            if (basisVector2 == LinBasisVector.Nx) return NzNx;
            if (basisVector2 == LinBasisVector.Ny) return NzNy;

            throw new InvalidOperationException();
        }

        throw new InvalidOperationException();
    }


    /// <summary>
    /// Gets the first item.
    /// </summary>
    public LinBasisVector Item1 { get; }

    /// <summary>
    /// Gets the second item.
    /// </summary>
    public LinBasisVector Item2 { get; }

    /// <summary>
    /// Gets the right normal.
    /// </summary>
    public LinBasisVector RightNormal
    {
        get
        {
            if (Item1 == LinBasisVector.Px)
            {
                if (Item2 == LinBasisVector.Py) return LinBasisVector.Pz;
                if (Item2 == LinBasisVector.Pz) return LinBasisVector.Ny;
                if (Item2 == LinBasisVector.Ny) return LinBasisVector.Nz;
                if (Item2 == LinBasisVector.Nz) return LinBasisVector.Py;

                throw new InvalidOperationException();
            }

            if (Item1 == LinBasisVector.Py)
            {
                if (Item2 == LinBasisVector.Pz) return LinBasisVector.Px;
                if (Item2 == LinBasisVector.Px) return LinBasisVector.Nz;
                if (Item2 == LinBasisVector.Nz) return LinBasisVector.Nx;
                if (Item2 == LinBasisVector.Nx) return LinBasisVector.Pz;

                throw new InvalidOperationException();
            }

            if (Item1 == LinBasisVector.Pz)
            {
                if (Item2 == LinBasisVector.Px) return LinBasisVector.Py;
                if (Item2 == LinBasisVector.Py) return LinBasisVector.Nx;
                if (Item2 == LinBasisVector.Nx) return LinBasisVector.Ny;
                if (Item2 == LinBasisVector.Ny) return LinBasisVector.Px;

                throw new InvalidOperationException();
            }

            if (Item1 == LinBasisVector.Nx)
            {
                if (Item2 == LinBasisVector.Py) return LinBasisVector.Nz;
                if (Item2 == LinBasisVector.Pz) return LinBasisVector.Py;
                if (Item2 == LinBasisVector.Ny) return LinBasisVector.Pz;
                if (Item2 == LinBasisVector.Nz) return LinBasisVector.Ny;

                throw new InvalidOperationException();
            }

            if (Item1 == LinBasisVector.Ny)
            {
                if (Item2 == LinBasisVector.Pz) return LinBasisVector.Nx;
                if (Item2 == LinBasisVector.Px) return LinBasisVector.Pz;
                if (Item2 == LinBasisVector.Nz) return LinBasisVector.Px;
                if (Item2 == LinBasisVector.Nx) return LinBasisVector.Nz;

                throw new InvalidOperationException();
            }

            if (Item1 == LinBasisVector.Nz)
            {
                if (Item2 == LinBasisVector.Px) return LinBasisVector.Ny;
                if (Item2 == LinBasisVector.Py) return LinBasisVector.Px;
                if (Item2 == LinBasisVector.Nx) return LinBasisVector.Py;
                if (Item2 == LinBasisVector.Ny) return LinBasisVector.Nx;

                throw new InvalidOperationException();
            }

            throw new InvalidOperationException();
        }
    }

    /// <summary>
    /// Gets the left normal.
    /// </summary>
    public LinBasisVector LeftNormal
    {
        get
        {
            if (Item1 == LinBasisVector.Px)
            {
                if (Item2 == LinBasisVector.Py) return LinBasisVector.Nz;
                if (Item2 == LinBasisVector.Pz) return LinBasisVector.Py;
                if (Item2 == LinBasisVector.Ny) return LinBasisVector.Pz;
                if (Item2 == LinBasisVector.Nz) return LinBasisVector.Ny;

                throw new InvalidOperationException();
            }

            if (Item1 == LinBasisVector.Py)
            {
                if (Item2 == LinBasisVector.Pz) return LinBasisVector.Nx;
                if (Item2 == LinBasisVector.Px) return LinBasisVector.Pz;
                if (Item2 == LinBasisVector.Nz) return LinBasisVector.Px;
                if (Item2 == LinBasisVector.Nx) return LinBasisVector.Nz;

                throw new InvalidOperationException();
            }

            if (Item1 == LinBasisVector.Pz)
            {
                if (Item2 == LinBasisVector.Px) return LinBasisVector.Ny;
                if (Item2 == LinBasisVector.Py) return LinBasisVector.Px;
                if (Item2 == LinBasisVector.Nx) return LinBasisVector.Py;
                if (Item2 == LinBasisVector.Ny) return LinBasisVector.Nx;

                throw new InvalidOperationException();
            }

            if (Item1 == LinBasisVector.Nx)
            {
                if (Item2 == LinBasisVector.Py) return LinBasisVector.Pz;
                if (Item2 == LinBasisVector.Pz) return LinBasisVector.Ny;
                if (Item2 == LinBasisVector.Ny) return LinBasisVector.Nz;
                if (Item2 == LinBasisVector.Nz) return LinBasisVector.Py;

                throw new InvalidOperationException();
            }

            if (Item1 == LinBasisVector.Ny)
            {
                if (Item2 == LinBasisVector.Pz) return LinBasisVector.Px;
                if (Item2 == LinBasisVector.Px) return LinBasisVector.Nz;
                if (Item2 == LinBasisVector.Nz) return LinBasisVector.Nx;
                if (Item2 == LinBasisVector.Nx) return LinBasisVector.Pz;

                throw new InvalidOperationException();
            }

            if (Item1 == LinBasisVector.Nz)
            {
                if (Item2 == LinBasisVector.Px) return LinBasisVector.Py;
                if (Item2 == LinBasisVector.Py) return LinBasisVector.Nx;
                if (Item2 == LinBasisVector.Nx) return LinBasisVector.Ny;
                if (Item2 == LinBasisVector.Ny) return LinBasisVector.Px;

                throw new InvalidOperationException();
            }

            throw new InvalidOperationException();
        }
    }
    
    /// <summary>
    /// Gets the mid vector.
    /// </summary>
    public LinFloat64Vector3D MidVector
    {
        get
        {
            var sqrt2Inv = 1d / Math.Sqrt(2);

            var x = 0d;
            var y = 0d;
            var z = 0d;

            if (Item1 == LinBasisVector.Px || Item2 == LinBasisVector.Px)
                x = sqrt2Inv;

            else if (Item1 == LinBasisVector.Nx || Item2 == LinBasisVector.Nx)
                x = -sqrt2Inv;

            if (Item1 == LinBasisVector.Py || Item2 == LinBasisVector.Py)
                y = sqrt2Inv;

            else if (Item1 == LinBasisVector.Ny || Item2 == LinBasisVector.Ny)
                y = -sqrt2Inv;

            if (Item1 == LinBasisVector.Pz || Item2 == LinBasisVector.Pz)
                z = sqrt2Inv;

            else if (Item1 == LinBasisVector.Nz || Item2 == LinBasisVector.Nz)
                z = -sqrt2Inv;

            return LinFloat64Vector3D.Create(x, y, z);
        }
    }


    private LinBasisVectorPair3D(LinBasisVector item1, LinBasisVector item2)
    {
        Item1 = item1;
        Item2 = item2;
    }

    /// <summary>
    /// Splits this object into its components.
    /// </summary>
    /// <param name="item1">The first item.</param>
    /// <param name="item2">The second item.</param>
    public void Deconstruct(out LinBasisVector item1, out LinBasisVector item2)
    {
        item1 = Item1;
        item2 = Item2;
    }
    

    /// <summary>
    /// Converts the vector pair to vector pair rotation quaternion.
    /// </summary>
    /// <param name="dstVectorPair">The dst vector pair.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns>The result.</returns>
    public LinFloat64Quaternion VectorPairToVectorPairRotationQuaternion(LinBasisVectorPair3D dstVectorPair, double tolerance = Float64Utils.DefaultTolerance)
    {
        var (srcAxis1, srcAxis2) = this;
        var (dstAxis1, dstAxis2) = dstVectorPair;

        var q1 =
            srcAxis1.VectorToVectorRotationQuaternion(dstAxis1);

        Debug.Assert(
            LinFloat64Vector3DUtils.L2NormSquared((q1.RotateVector(srcAxis1) - dstAxis1)).IsNearZero(tolerance)
        );

        var axis2Rotated =
            q1.RotateVector(srcAxis2).ToUnitLinVector3D();

        var q2 =
            axis2Rotated.VectorToVectorRotationQuaternion(dstAxis2, dstAxis1);

        var quaternion =
            q2.Concatenate(q1);

        Debug.Assert(
            LinFloat64Vector3DUtils.L2NormSquared((quaternion.RotateVector(srcAxis1) - dstAxis1)).IsNearZero(tolerance)
        );

        Debug.Assert(
            LinFloat64Vector3DUtils.L2NormSquared((quaternion.RotateVector(srcAxis2) - dstAxis2)).IsNearZero(tolerance)
        );

        return quaternion;
    }

    /// <summary>
    /// Converts the vector pair to vector pair rotation quaternion.
    /// </summary>
    /// <param name="dstVector1">The first dst vector.</param>
    /// <param name="dstVector2">The second dst vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns>The result.</returns>
    public LinFloat64Quaternion VectorPairToVectorPairRotationQuaternion(ILinFloat64Vector3D dstVector1, ILinFloat64Vector3D dstVector2, double tolerance = Float64Utils.DefaultTolerance)
    {
        Debug.Assert(
            dstVector1.IsNearUnitVector(tolerance) &&
            dstVector2.IsNearUnitVector(tolerance) &&
            dstVector1.VectorDot(dstVector2).IsNearZero(tolerance)
        );

        var (axis1, axis2) = this;

        var q1 =
            axis1.VectorToVectorRotationQuaternion(dstVector1);

        Debug.Assert(
            LinFloat64Vector3DUtils.L2NormSquared((q1.RotateVector(axis1) - dstVector1)).IsNearZero(tolerance)
        );

        var axis2Rotated =
            q1.RotateVector(axis2).ToUnitLinVector3D();

        var q2 =
            axis2Rotated.VectorToVectorRotationQuaternion(dstVector2, dstVector1);

        var quaternion =
            q2.Concatenate(q1);

        Debug.Assert(
            LinFloat64Vector3DUtils.L2NormSquared((quaternion.RotateVector(axis1) - dstVector1)).IsNearZero(tolerance)
        );

        Debug.Assert(
            LinFloat64Vector3DUtils.L2NormSquared((quaternion.RotateVector(axis2) - dstVector2)).IsNearZero(tolerance)
        );

        return quaternion;
    }

    /// <summary>
    /// Converts the vector pair to vector pair rotation quaternion pair.
    /// </summary>
    /// <param name="dstVector1">The first dst vector.</param>
    /// <param name="dstVector2">The second dst vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<LinFloat64Quaternion> VectorPairToVectorPairRotationQuaternionPair(ILinFloat64Vector3D dstVector1, ILinFloat64Vector3D dstVector2)
    {
        Debug.Assert(
            dstVector1.L2NormSquared().IsNearEqual(1) &&
            dstVector2.L2NormSquared().IsNearEqual(1)
        );

        var (axis1, axis2) = this;

        var q1 =
            axis1.VectorToVectorRotationQuaternion(dstVector1);

        var axis2Rotated =
            q1.RotateVector(axis2).ToUnitLinVector3D();

        var q2 =
            axis2Rotated.VectorToVectorRotationQuaternion(dstVector2, dstVector1);

        Debug.Assert(
            LinFloat64Vector3DUtils.L2NormSquared((q2.Concatenate(q1).RotateVector(axis1) - dstVector1)).IsNearZero()
        );

        Debug.Assert(
            LinFloat64Vector3DUtils.L2NormSquared((q2.Concatenate(q1).RotateVector(axis2) - dstVector2)).IsNearZero()
        );

        return new Pair<LinFloat64Quaternion>(q1, q2);
    }
    
    /// <summary>
    /// Gets the axis 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector GetAxis3D()
    {
        return RightNormal;
    }

}