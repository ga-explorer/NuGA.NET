using System.Collections;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Versors;

/// <summary>
/// Represents a pure versors sequence.
/// </summary>
public sealed class XGaFloat64PureVersorsSequence : 
    XGaFloat64VersorBase, 
    IXGaFloat64OutermorphismSequence,
    IReadOnlyList<XGaFloat64PureVersor>
{
    /// <summary>
    /// Creates the identity.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <returns>The identity.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64PureVersorsSequence CreateIdentity(XGaFloat64Processor metric)
    {
        return new XGaFloat64PureVersorsSequence(metric);
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="vectorStorages">The vector storages.</param>
    /// <returns>The resulting pure versors sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64PureVersorsSequence Create(params XGaFloat64Vector[] vectorStorages)
    {
        return new XGaFloat64PureVersorsSequence(
            vectorStorages.Select(XGaFloat64PureVersor.Create).ToList()
        );
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="vectorStorages">The vector storages.</param>
    /// <returns>The resulting pure versors sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64PureVersorsSequence Create(IEnumerable<XGaFloat64Vector> vectorStorages)
    {
        return new XGaFloat64PureVersorsSequence(
            vectorStorages.Select(XGaFloat64PureVersor.Create).ToList()
        );
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="versors">The versors.</param>
    /// <returns>The resulting pure versors sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64PureVersorsSequence Create(params XGaFloat64PureVersor[] versors)
    {
        return new XGaFloat64PureVersorsSequence(versors.ToList());
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="versors">The versors.</param>
    /// <returns>The resulting pure versors sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64PureVersorsSequence Create(IEnumerable<XGaFloat64PureVersor> versors)
    {
        return new XGaFloat64PureVersorsSequence(versors.ToList());
    }


    private readonly List<XGaFloat64PureVersor> _versorsList;
        
        
    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count 
        => _versorsList.Count;

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    public XGaFloat64PureVersor this[int index]
    {
        get => _versorsList[index];
        set => _versorsList[index] = 
            value 
            ?? throw new ArgumentNullException(nameof(value));
    }


    private XGaFloat64PureVersorsSequence(XGaFloat64Processor metric)
        : base(metric)
    {
        _versorsList = [];
    }

    private XGaFloat64PureVersorsSequence(List<XGaFloat64PureVersor> versorsList)
        : base(versorsList.First().Processor)
    {
        _versorsList = versorsList;
    }


    /// <summary>
    /// Gets the versor.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The versor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureVersor GetVersor(int index)
    {
        return _versorsList[index];
    }

    /// <summary>
    /// Appends the versor.
    /// </summary>
    /// <param name="versor">The versor.</param>
    /// <returns>The resulting pure versors sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureVersorsSequence AppendVersor(XGaFloat64PureVersor versor)
    {
        _versorsList.Add(versor);

        return this;
    }

    /// <summary>
    /// Prepends the versor.
    /// </summary>
    /// <param name="versor">The versor.</param>
    /// <returns>The resulting pure versors sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureVersorsSequence PrependVersor(XGaFloat64PureVersor versor)
    {
        _versorsList.Insert(0, versor);

        return this;
    }

    /// <summary>
    /// Inserts the versor.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <param name="versor">The versor.</param>
    /// <returns>The resulting pure versors sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureVersorsSequence InsertVersor(int index, XGaFloat64PureVersor versor)
    {
        _versorsList.Insert(index, versor);

        return this;
    }

    /// <summary>
    /// Gets the sub sequence.
    /// </summary>
    /// <param name="startIndex">The start index.</param>
    /// <param name="count">The number of items.</param>
    /// <returns>The sub sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureVersorsSequence GetSubSequence(int startIndex, int count)
    {
        return new XGaFloat64PureVersorsSequence(
            _versorsList.Skip(startIndex).Take(count).ToList()
        );
    }

    /// <summary>
    /// Gets the reflections.
    /// </summary>
    /// <param name="storage">The storage.</param>
    /// <returns>The reflections.</returns>
    public IEnumerable<XGaFloat64Multivector> GetReflections(XGaFloat64Multivector storage)
    {
        var v = storage;

        yield return v;

        foreach (var versor in _versorsList)
        {
            v = versor.Map(v);

            yield return v;
        }
    }


    /// <summary>
    /// Gets the reflection arrays.
    /// </summary>
    /// <param name="rowsCount">The rows count.</param>
    /// <returns>The reflection arrays.</returns>
    public IEnumerable<Matrix<double>> GetReflectionArrays(int rowsCount)
    {
        var f = 
            Processor.CreateFreeFrameOfBasis(rowsCount);

        yield return f.GetMatrix(rowsCount);

        foreach (var versor in _versorsList)
            yield return versor.OmMap(f).GetMatrix(rowsCount);
    }
        
    /// <summary>
    /// Gets the final versor.
    /// </summary>
    /// <returns>The final versor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Versor GetFinalVersor()
    {
        var storage = 
            _versorsList
                .Skip(1)
                .Select(r => (XGaFloat64Multivector) r.Vector)
                .Aggregate(
                    (XGaFloat64Multivector) _versorsList[0].Vector, 
                    (current, rotor) => rotor.Gp(current)
                );

        return XGaFloat64Versor.Create(
            storage,
            _versorsList.Aggregate(1d, (square, versor) => square * versor.Vector.SpSquared())
        );
    }

    /// <summary>
    /// Creates the pure rotors sequence.
    /// </summary>
    /// <returns>The pure rotors sequence.</returns>
    public XGaFloat64PureRotorSequence CreatePureRotorsSequence()
    {
        if (_versorsList.Count % 2 != 0)
            throw new InvalidOperationException();

        var rotorsCount = _versorsList.Count / 2;

        var simpleRotorsArray = new XGaFloat64PureRotor[rotorsCount];

        for (var i = 0; i < rotorsCount; i++)
        {
            // Versors are stored without normalization, rotors need unit vectors
            var v1 = _versorsList[2 * i + 1].Vector.DivideByMagnitude();
            var v2 = _versorsList[2 * i].Vector.DivideByMagnitude();

            var scalar = v1.Sp(v2);
            var bivector = v1.Op(v2);

            simpleRotorsArray[i] = XGaFloat64PureRotor.Create(scalar, bivector);
        }

        return XGaFloat64PureRotorSequence.Create(
            simpleRotorsArray
        );
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return _versorsList.All(versor => versor.IsValid());
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMap(XGaFloat64Vector mv)
    {
        return _versorsList
            .Aggregate(
                mv, 
                (bv, rotor) => rotor.OmMap(bv)
            );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMap(XGaFloat64Bivector mv)
    {
        return _versorsList
            .Aggregate(
                mv, 
                (bv, rotor) => rotor.OmMap(bv)
            );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector kVector)
    {
        return _versorsList
            .Aggregate(
                kVector, 
                (kv, rotor) => rotor.OmMap(kv)
            );
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector OmMap(XGaFloat64Multivector mv)
    {
        return _versorsList
            .Aggregate(
                mv, 
                (current, rotor) => rotor.OmMap(current)
            );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64Versor GetVersorInverse()
    {
        return new XGaFloat64PureVersorsSequence(
            _versorsList
                .Select(r => r.GetPureDualVersorInverse())
                .Reverse()
                .ToList()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivector()
    {
        // The first versor of the sequence is applied first, so it is the last factor
        return ((IEnumerable<XGaFloat64PureVersor>) _versorsList)
            .Reverse()
            .Select(r => r.Vector)
            .Gp();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivectorReverse()
    {
        return _versorsList
            .Select(r => r.Vector)
            .Gp();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivectorInverse()
    {
        return _versorsList
            .Select(r => r.VectorInverse)
            .Gp();
    }
        
    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<XGaFloat64PureVersor> GetEnumerator()
    {
        return _versorsList.GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }

    /// <summary>
    /// Gets the leaf outermorphisms.
    /// </summary>
    /// <returns>The leaf outermorphisms.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<IXGaFloat64Outermorphism> GetLeafOutermorphisms()
    {
        return _versorsList;
    }
}