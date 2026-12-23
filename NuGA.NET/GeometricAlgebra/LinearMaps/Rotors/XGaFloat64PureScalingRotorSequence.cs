using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.Frames;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;

/// <summary>
/// Represents a pure scaling rotor sequence.
/// </summary>
public sealed class XGaFloat64PureScalingRotorSequence : 
    XGaFloat64ScalingRotorBase, 
    IXGaFloat64OutermorphismSequence,
    IReadOnlyList<XGaFloat64PureScalingRotor>
{
    /// <summary>
    /// Creates the identity.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <returns>The identity.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64PureScalingRotorSequence CreateIdentity(XGaFloat64Processor metric)
    {
        return new XGaFloat64PureScalingRotorSequence(
            [XGaFloat64PureScalingRotor.CreateIdentity(metric)]
        );
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="rotorsList">The rotors list.</param>
    /// <returns>The resulting pure scaling rotor sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64PureScalingRotorSequence Create(params XGaFloat64PureScalingRotor[] rotorsList)
    {
        return new XGaFloat64PureScalingRotorSequence(rotorsList);
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="rotorsList">The rotors list.</param>
    /// <returns>The resulting pure scaling rotor sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64PureScalingRotorSequence Create(IEnumerable<XGaFloat64PureScalingRotor> rotorsList)
    {
        return new XGaFloat64PureScalingRotorSequence([..rotorsList]);
    }

    /// <summary>
    /// Creates from orthonormal Euclidean frames.
    /// </summary>
    /// <param name="sourceFrame">The source frame.</param>
    /// <param name="targetFrame">The target frame.</param>
    /// <param name="fullScalingRotorsFlag">The full scaling rotors flag.</param>
    /// <returns>The from orthonormal Euclidean frames.</returns>
    public static XGaFloat64PureScalingRotorSequence CreateFromOrthonormalEuclideanFrames(XGaFloat64VectorFrame sourceFrame, XGaFloat64VectorFrame targetFrame, bool fullScalingRotorsFlag = false)
    {
        Debug.Assert(targetFrame.Count == sourceFrame.Count);
        Debug.Assert(sourceFrame.IsOrthonormal() && targetFrame.IsOrthonormal());
        Debug.Assert(sourceFrame.HasSameHandedness(targetFrame));

        var n = fullScalingRotorsFlag 
            ? sourceFrame.Count 
            : sourceFrame.Count - 1;

        return new XGaFloat64PureScalingRotorSequence(
            XGaFloat64RotorUtils
                .GetEuclideanFrameRotors(sourceFrame, targetFrame, Enumerable.Range(0, n))
                .Select(r => r.CreatePureScalingRotor(1d))
                .ToArray()
        );
    }

    /// <summary>
    /// Creates from orthonormal Euclidean frames.
    /// </summary>
    /// <param name="sourceFrame">The source frame.</param>
    /// <param name="targetFrame">The target frame.</param>
    /// <param name="sequenceArray">The sequence array.</param>
    /// <returns>The from orthonormal Euclidean frames.</returns>
    public static XGaFloat64PureScalingRotorSequence CreateFromOrthonormalEuclideanFrames(XGaFloat64VectorFrame sourceFrame, XGaFloat64VectorFrame targetFrame, int[] sequenceArray)
    {
        Debug.Assert(targetFrame.Count == sourceFrame.Count);
        Debug.Assert(sourceFrame.IsOrthonormal() && targetFrame.IsOrthonormal());
        Debug.Assert(sourceFrame.HasSameHandedness(targetFrame));

        Debug.Assert(sequenceArray.Length == sourceFrame.Count - 1);
        Debug.Assert(sequenceArray.Min() >= 0);
        Debug.Assert(sequenceArray.Max() < sourceFrame.Count);
        Debug.Assert(sequenceArray.Distinct().Count() == sourceFrame.Count - 1);

        return new XGaFloat64PureScalingRotorSequence(
            XGaFloat64RotorUtils
                .GetEuclideanFrameRotors(sourceFrame, targetFrame, sequenceArray)
                .Select(r => r.CreatePureScalingRotor(1d))
                .ToArray()
        );
    }

    /// <summary>
    /// Creates from Euclidean frames.
    /// </summary>
    /// <param name="baseSpaceDimensions">The base space dimensions.</param>
    /// <param name="sourceFrame">The source frame.</param>
    /// <param name="targetFrame">The target frame.</param>
    /// <returns>The from Euclidean frames.</returns>
    public static XGaFloat64PureScalingRotorSequence CreateFromEuclideanFrames(int baseSpaceDimensions, XGaFloat64VectorFrame sourceFrame, XGaFloat64VectorFrame targetFrame)
    {
        Debug.Assert(targetFrame.Count == sourceFrame.Count);
        Debug.Assert(sourceFrame.HasSameHandedness(targetFrame));

        var subspace =
            sourceFrame.Processor.CreatePseudoScalarSubspace(baseSpaceDimensions);

        // Only the orthogonal parts of the frame vectors, relative to the previous ones,
        // decide the rotors, so orthonormalize the two frames first
        var sourceVectors =
            sourceFrame.Select(v => subspace.Project(v)).ApplyGramSchmidt(true);

        var targetVectors =
            targetFrame.Select(v => subspace.Project(v)).ApplyGramSchmidt(true);

        if (sourceVectors.Count != sourceFrame.Count || targetVectors.Count != targetFrame.Count)
            throw new InvalidOperationException("The frame vectors are not linearly independent");

        // The scaling of the whole frame is given by its first vector
        var scalingFactor =
            targetFrame[0].EMagnitude() / sourceFrame[0].EMagnitude();

        return new XGaFloat64PureScalingRotorSequence(
            XGaFloat64RotorUtils
                .GetEuclideanFrameRotors(
                    sourceVectors,
                    targetVectors,
                    Enumerable.Range(0, sourceFrame.Count - 1)
                ).Select((r, i) => r.CreatePureScalingRotor(i == 0 ? scalingFactor : 1d))
                .ToArray()
        );
    }

    //public static PureScalingRotorsSequence<double> CreateOrthogonalScalingRotors(double[,] rotationMatrix)
    //{
    //    var evdSolver = Matrix<double>.Build.DenseOfArray(rotationMatrix).Evd();

    //    var eigenValuesReal = evdSolver.EigenValues.Real();
    //    var eigenValuesImag = evdSolver.EigenValues.Imaginary();
    //    var eigenVectors = evdSolver.EigenVectors;

    //    //TODO: Complete this

    //    return new PureScalingRotorsSequence<double>(
    //        ScalarAlgebraFloat64Processor.Instance.CreateGeometricAlgebraEuclideanProcessor(63)
    //    );
    //}


    private readonly IReadOnlyList<XGaFloat64PureScalingRotor> _rotorsList;


    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count 
        => _rotorsList.Count;

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    public XGaFloat64PureScalingRotor this[int index]
    {
        get => _rotorsList[index];
        //set => _rotorsList[index] = value ?? throw new ArgumentNullException(nameof(value));
    }

        
    private XGaFloat64PureScalingRotorSequence(IReadOnlyList<XGaFloat64PureScalingRotor> rotorsList)
        : base(rotorsList[0].Processor)
    {
        _rotorsList = rotorsList;
    }

        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return _rotorsList.All(rotor => rotor.IsValid());
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivector()
    {
        // The first rotor of the sequence is applied first, so it is the last factor
        return _rotorsList
            .Reverse()
            .Select(r => r.Multivector)
            .Gp();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivectorReverse()
    {
        return _rotorsList
            .Select(r => r.MultivectorReverse)
            .Gp();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivectorInverse()
    {
        return GetMultivectorReverse().Divide(GetScalingFactor());
    }
        
    /// <summary>
    /// Validates the rotation.
    /// </summary>
    /// <param name="sourceFrame">The source frame.</param>
    /// <param name="targetFrame">The target frame.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public bool ValidateRotation(XGaFloat64VectorFrame sourceFrame, XGaFloat64VectorFrame targetFrame)
    {
        if (sourceFrame.Count != targetFrame.Count)
            return false;

        var rotatedFrame = Rotate(sourceFrame);

        return rotatedFrame
            .Select((v, i) => (targetFrame[i] - v).IsNearZero())
            .All(isNearZero => isNearZero);
    }
        

    /// <summary>
    /// Gets the scaling rotor.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The scaling rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureScalingRotor GetScalingRotor(int index)
    {
        return _rotorsList[index];
    }
        
    /// <summary>
    /// Gets the sub sequence.
    /// </summary>
    /// <param name="startIndex">The start index.</param>
    /// <param name="count">The number of items.</param>
    /// <returns>The sub sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureScalingRotorSequence GetSubSequence(int startIndex, int count)
    {
        return new XGaFloat64PureScalingRotorSequence(
            [.._rotorsList.Skip(startIndex).Take(count)]
        );
    }

    /// <summary>
    /// Gets the rotations.
    /// </summary>
    /// <param name="storage">The storage.</param>
    /// <returns>The rotations.</returns>
    public IEnumerable<XGaFloat64Multivector> GetRotations(XGaFloat64Multivector storage)
    {
        var v = storage;

        yield return v;

        foreach (var rotor in _rotorsList)
        {
            v = rotor.Map(v);

            yield return v;
        }
    }

    /// <summary>
    /// Gets the rotations.
    /// </summary>
    /// <param name="frame">The vector frame.</param>
    /// <returns>The rotations.</returns>
    public IEnumerable<XGaFloat64VectorFrame> GetRotations(XGaFloat64VectorFrame frame)
    {
        var f = frame;

        yield return f;

        foreach (var rotor in _rotorsList)
        {
            f = rotor.OmMap(f);

            yield return f;
        }
    }

    /// <summary>
    /// Gets the rotation matrices.
    /// </summary>
    /// <param name="rowsCount">The rows count.</param>
    /// <returns>The rotation matrices.</returns>
    public IEnumerable<Matrix<double>> GetRotationMatrices(int rowsCount)
    {
        var f = 
            Processor.CreateFreeFrameOfBasis(rowsCount);

        yield return f.GetMatrix(rowsCount);

        foreach (var rotor in _rotorsList)
            yield return rotor.OmMap(f).GetMatrix(rowsCount);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double GetScalingFactor()
    {
        return _rotorsList
            .Select(r => r.GetScalingFactor())
            .Aggregate(1d, (d, d1) => d * d1);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64ScalingRotor GetScalingRotorInverse()
    {
        return new XGaFloat64PureScalingRotorSequence(
            [
                .._rotorsList
                    .Select(r => r.GetPureScalingRotorInverse())
                    .Reverse()
            ]
        );
    }
        

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMap(XGaFloat64Vector mv)
    {
        return _rotorsList
            .Aggregate(
                mv, 
                (bv, rotor) => rotor.OmMap(bv)
            );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMap(XGaFloat64Bivector mv)
    {
        return _rotorsList
            .Aggregate(
                mv, 
                (bv, rotor) => rotor.OmMap(bv)
            );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector mv)
    {
        return _rotorsList
            .Aggregate(
                mv, 
                (kv, rotor) => rotor.OmMap(kv)
            );
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector OmMap(XGaFloat64Multivector mv)
    {
        return _rotorsList
            .Aggregate(
                mv, 
                (current, rotor) => rotor.OmMap(current)
            );
    }


    /// <summary>
    /// Rotates the given operand.
    /// </summary>
    /// <param name="frame">The vector frame.</param>
    /// <returns>The resulting vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64VectorFrame Rotate(XGaFloat64VectorFrame frame)
    {
        return _rotorsList
            .Aggregate(
                frame, 
                (current, rotor) => rotor.OmMap(current)
            );
    }

    /// <summary>
    /// Gets the final scaling rotor.
    /// </summary>
    /// <returns>The final scaling rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64ScalingRotor GetFinalScalingRotor()
    {
        var storage = _rotorsList
            .Skip(1)
            .Select(r => r.Multivector)
            .Aggregate(
                _rotorsList[0].GetMultivector(), 
                (current, rotor) => 
                    rotor.Gp(current)
            );

        return XGaFloat64ScalingRotor.Create(storage);
    }

    /// <summary>
    /// Gets the final scaling rotor matrix.
    /// </summary>
    /// <param name="rowsCount">The rows count.</param>
    /// <returns>The final scaling rotor matrix.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Matrix<double> GetFinalScalingRotorMatrix(int rowsCount)
    {
        return Rotate(
            Processor.CreateFreeFrameOfBasis(rowsCount)
        ).GetMatrix(rowsCount);
    }

    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<XGaFloat64PureScalingRotor> GetEnumerator()
    {
        return _rotorsList.GetEnumerator();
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
        return _rotorsList;
    }
}