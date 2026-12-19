using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using System.Text;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.GeometricAlgebra.Subspaces;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Permutations;

namespace NuGA.NET.GeometricAlgebra.Frames;

/// <summary>
/// Represents a vector frame.
/// </summary>
public class XGaFloat64VectorFrame :
    IXGaFloat64VectorFrame
{
    /// <summary>
    /// Creates the given operand.
    /// </summary>
    /// <param name="frameSpecs">The frame specs.</param>
    /// <param name="vectorList">The vector list.</param>
    /// <returns>The resulting vector frame.</returns>
    internal static XGaFloat64VectorFrame Create(XGaFloat64VectorFrameSpecs frameSpecs, IEnumerable<XGaFloat64Vector> vectorList)
    {
        return new XGaFloat64VectorFrame(
            frameSpecs,
            vectorList.ToArray()
        );
    }


    private readonly IReadOnlyList<XGaFloat64Vector> _vectorList;

        
    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public XGaFloat64Processor Processor
        => _vectorList[0].Processor;

    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric
        => _vectorList[0].Metric;
        
    /// <summary>
    /// Gets the dimension of the smallest base vector space containing all basis vectors used by this object.
    /// </summary>
    public int VSpaceDimensions 
        => _vectorList.GetVSpaceDimensions();
        
    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count
        => _vectorList.Count;

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    public XGaFloat64Vector this[int index]
    {
        get => _vectorList[index];
        //set => _vectorList[index] = value ?? throw new ArgumentNullException(nameof(value));
    }

    /// <summary>
    /// Gets the frame specs.
    /// </summary>
    public XGaFloat64VectorFrameSpecs FrameSpecs { get; }

        
    private XGaFloat64VectorFrame(XGaFloat64VectorFrameSpecs frameSpecs, IReadOnlyList<XGaFloat64Vector> vectorList)
    {
        _vectorList = vectorList;
        FrameSpecs = frameSpecs;
    }


    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public bool IsValid()
    {
        return _vectorList.All(v => v.IsValid());
    }

    //public XGaFloat64VectorFrame AppendVector(XGaFloat64Vector vector)
    //{
    //    _vectorList.Add(vector);

    //    return this;
    //}

    //public XGaFloat64VectorFrame AppendVectors(params XGaFloat64Vector[] vectorsList)
    //{
    //    foreach (var vector in vectorsList)
    //        _vectorList.Add(vector);

    //    return this;
    //}

    //public XGaFloat64VectorFrame PrependVector(XGaFloat64Vector vector)
    //{
    //    _vectorList.Insert(0, vector);

    //    return this;
    //}

    //public XGaFloat64VectorFrame InsertVector(int index, XGaFloat64Vector vector)
    //{
    //    _vectorList.Insert(index, vector);

    //    return this;
    //}


    /// <summary>
    /// Gets the sub frame.
    /// </summary>
    /// <param name="startIndex">The start index.</param>
    /// <param name="count">The number of items.</param>
    /// <returns>The sub frame.</returns>
    public XGaFloat64VectorFrame GetSubFrame(int startIndex, int count)
    {
        return new XGaFloat64VectorFrame(
            FrameSpecs,
            _vectorList.Skip(startIndex).Take(count).ToArray()
        );
    }

    /// <summary>
    /// Gets the negative frame.
    /// </summary>
    /// <returns>The negative frame.</returns>
    public XGaFloat64VectorFrame GetNegativeFrame()
    {
        return new XGaFloat64VectorFrame(
            FrameSpecs,
            _vectorList.Select(v => v.Negative()).ToArray()
        );
    }

    /// <summary>
    /// Gets the orthonormal frame.
    /// </summary>
    /// <returns>The orthonormal frame.</returns>
    public XGaFloat64VectorFrame GetOrthonormalFrame()
    {
        if (FrameSpecs.Orthonormal == true)
            return FrameSpecs.UnitNormSquared == true
                ? this
                : GetUnitNormFrame();

        var orthogonalVector = _vectorList[0];
        var vectorStoragesList = new List<XGaFloat64Vector>
        {
            orthogonalVector.Divide(orthogonalVector.Magnitude())
        };

        XGaFloat64KVector mv1 = orthogonalVector;

        for (var i = 1; i < _vectorList.Count; i++)
        {
            var mv2 = mv1.Op(_vectorList[i]);

            orthogonalVector =
                mv1.Reverse().Gp(mv2).GetVectorPart();

            vectorStoragesList.Add(
                orthogonalVector.Divide(orthogonalVector.Magnitude())
            );

            mv1 = mv2;
        }

        var frameSpecs = new XGaFloat64VectorFrameSpecs()
        {
            EqualNormSquared = true,
            EqualScalarProduct = null,
            LinearlyIndependent = true,
            Orthogonal = true,
            UnitNormSquared = true
        };

        return new XGaFloat64VectorFrame(
            frameSpecs,
            vectorStoragesList
        );
    }

    /// <summary>
    /// Gets the orthogonal frame.
    /// </summary>
    /// <returns>The orthogonal frame.</returns>
    public XGaFloat64VectorFrame GetOrthogonalFrame()
    {
        if (FrameSpecs.Orthogonal == true)
            return this;

        var orthogonalVector = _vectorList[0];
        var vectorStoragesList = new List<XGaFloat64Vector>
        {
            orthogonalVector
        };

        XGaFloat64KVector mv1 = orthogonalVector;

        for (var i = 1; i < _vectorList.Count; i++)
        {
            var mv2 = mv1.Op(_vectorList[i]);

            orthogonalVector =
                mv1.Reverse().Gp(mv2).GetVectorPart();

            vectorStoragesList.Add(orthogonalVector);

            mv1 = mv2;
        }

        var frameSpecs = new XGaFloat64VectorFrameSpecs()
        {
            EqualNormSquared = null,
            EqualScalarProduct = null,
            LinearlyIndependent = FrameSpecs.LinearlyIndependent,
            Orthogonal = true,
            UnitNormSquared = null
        };

        return new XGaFloat64VectorFrame(
            frameSpecs,
            vectorStoragesList
        );
    }

    /// <summary>
    /// Gets the swapped pairs frame.
    /// </summary>
    /// <returns>The swapped pairs frame.</returns>
    public XGaFloat64VectorFrame GetSwappedPairsFrame()
    {
        var frame = new List<XGaFloat64Vector>();

        //Swap each pair of two consecutive vectors in the frame
        for (var i = 0; i < _vectorList.Count - 1; i += 2)
        {
            frame.Add(_vectorList[i + 1]);
            frame.Add(_vectorList[i]);
        }

        if (_vectorList.Count % 2 == 1)
        {
            //To keep the same handedness we count the number of swaps and
            //negate the final vector if the number is odd

            var numberOfSwaps = (_vectorList.Count - 1) / 2;

            var lastVector = numberOfSwaps % 2 == 0
                ? _vectorList[^1]
                : _vectorList[^1].Negative();

            frame.Add(lastVector);
        }

        return new XGaFloat64VectorFrame(
            FrameSpecs,
            frame
        );
    }

    /// <summary>
    /// Gets the subspace.
    /// </summary>
    /// <returns>The subspace.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Subspace GetSubspace()
    {
        var blade = 
            FrameSpecs.LinearlyIndependent.HasValue && 
            FrameSpecs.LinearlyIndependent.Value
                ? _vectorList.Op(Processor) 
                : Processor.SpanToBlade(_vectorList);

        return new XGaFloat64Subspace(blade);
    }

    /// <summary>
    /// Determines whether this object is orthonormal.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public bool IsOrthonormal()
    {
        for (var i = 0; i < Count; i++)
        {
            var v1 = _vectorList[i];

            var dii = v1.SpSquared() - 1d;

            if (!dii.IsNearZero())
                return false;

            for (var j = i + 1; j < Count; j++)
            {
                var dij = v1.Sp(_vectorList[j]);

                if (!dij.IsNearZero())
                    return false;
            }
        }

        return true;
    }

    /// <summary>
    /// Determines whether this object has same handedness.
    /// </summary>
    /// <param name="targetFrame">The target frame.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public bool HasSameHandedness(XGaFloat64VectorFrame targetFrame)
    {
        var ps1 = GetSubspace();
        var ps2 = targetFrame.GetSubspace();
        var s = ps1.GetBlade() - ps2.GetBlade();

        //var s = GetPseudoScalar() - targetFrame.GetPseudoScalar();

        return s.IsZero;
    }

    /// <summary>
    /// Gets the rotors to frame.
    /// </summary>
    /// <param name="targetFrame">The target frame.</param>
    /// <returns>The rotors to frame.</returns>
    public IEnumerable<XGaFloat64Rotor> GetRotorsToFrame(XGaFloat64VectorFrame targetFrame)
    {
        Debug.Assert(targetFrame.Count == Count);
        Debug.Assert(IsOrthonormal() && targetFrame.IsOrthonormal());
        Debug.Assert(HasSameHandedness(targetFrame));

        var sourceFrame = new XGaFloat64Vector[Count];

        for (var i = 0; i < Count; i++)
            sourceFrame[i] = _vectorList[i];

        for (var i = 0; i < Count - 1; i++)
        {
            var rotor =
                XGaFloat64Rotor.CreateEuclideanPureRotor(
                    sourceFrame[i],
                    targetFrame[i]
                );

            yield return rotor;

            for (var j = i + 1; j < Count; j++)
                sourceFrame[j] = rotor.OmMap(sourceFrame[j]);
        }
    }

    /// <summary>
    /// Gets the rotors to frame.
    /// </summary>
    /// <param name="targetFrame">The target frame.</param>
    /// <param name="basisRotationOrderList">The basis rotation order list.</param>
    /// <returns>The rotors to frame.</returns>
    public IEnumerable<XGaFloat64Rotor> GetRotorsToFrame(XGaFloat64VectorFrame targetFrame, params int[] basisRotationOrderList)
    {
        Debug.Assert(targetFrame.Count == Count);
        Debug.Assert(IsOrthonormal() && targetFrame.IsOrthonormal());
        Debug.Assert(HasSameHandedness(targetFrame));
        //Debug.Assert(GeoPoTNumUtils.ValidateIndexPermutationList(basisRotationOrderList));

        var sourceFrame = new XGaFloat64Vector[Count];

        for (var i = 0; i < Count; i++)
            sourceFrame[i] = _vectorList[i];

        for (var i = 0; i < Count - 1; i++)
        {
            var vectorIndex = basisRotationOrderList[i];

            var rotor =
                XGaFloat64Rotor.CreateEuclideanPureRotor(
                    sourceFrame[vectorIndex],
                    targetFrame[vectorIndex]
                );

            yield return rotor;

            for (var j = i + 1; j < Count; j++)
            {
                var vectorIndex1 = basisRotationOrderList[j];

                sourceFrame[vectorIndex1] =
                    rotor.OmMap(sourceFrame[vectorIndex1]);
            }
        }
    }

    /// <summary>
    /// Gets the angles to frame.
    /// </summary>
    /// <param name="targetFrame">The target frame.</param>
    /// <returns>The angles to frame.</returns>
    public IEnumerable GetAnglesToFrame(XGaFloat64VectorFrame targetFrame)
    {
        Debug.Assert(targetFrame.Count == Count);

        for (var i = 0; i < Count; i++)
        {
            var v1 = this[i];
            var v2 = targetFrame[i];

            yield return (v1.ESp(v2) / (v1.ESpSquared() * v2.ESpSquared()).Sqrt()).ArcCos();
        }
    }

    /// <summary>
    /// Gets the frame permutations.
    /// </summary>
    /// <returns>The frame permutations.</returns>
    public IEnumerable<XGaFloat64VectorFrame> GetFramePermutations()
    {
        var indexPermutationsList =
            PermutationsUtils.GetIndexPermutations(Count);

        foreach (var indexPermutation in indexPermutationsList)
        {
            var frame = 
                indexPermutation
                    .Select(index => _vectorList[index])
                    .ToArray();

            yield return new XGaFloat64VectorFrame(FrameSpecs, frame);
        }
    }

    /// <summary>
    /// Gets the projection on frame.
    /// </summary>
    /// <param name="frame">The vector frame.</param>
    /// <returns>The projection on frame.</returns>
    public XGaFloat64VectorFrame GetProjectionOnFrame(XGaFloat64VectorFrame frame)
    {
        var ps = frame.GetSubspace();

        return new XGaFloat64VectorFrame(
            XGaFloat64VectorFrameSpecs.CreateUndefinedSpecs(),
            _vectorList.Select(v => ps.Project(v)).ToArray()
        );
    }

    /// <summary>
    /// Gets the unit norm frame.
    /// </summary>
    /// <returns>The unit norm frame.</returns>
    public XGaFloat64VectorFrame GetUnitNormFrame()
    {
        if (FrameSpecs.UnitNormSquared == true)
            return this;

        var frameSpecs = new XGaFloat64VectorFrameSpecs()
        {
            EqualNormSquared = true,
            EqualScalarProduct = FrameSpecs.EqualScalarProduct,
            LinearlyIndependent = FrameSpecs.LinearlyIndependent,
            Orthogonal = FrameSpecs.Orthogonal,
            UnitNormSquared = true
        };

        return new XGaFloat64VectorFrame(
            frameSpecs,
            _vectorList.Select(v => 
                v.Divide(v.EMagnitude())
            ).ToArray()
        );
    }

    /// <summary>
    /// Gets the matrix.
    /// </summary>
    /// <returns>The matrix.</returns>
    public Matrix<double> GetMatrix()
    {
        return GetMatrix(Count);
    }

    /// <summary>
    /// Gets the matrix.
    /// </summary>
    /// <param name="rowsCount">The rows count.</param>
    /// <returns>The matrix.</returns>
    public Matrix<double> GetMatrix(int rowsCount)
    {
        var colsCount = Count;
        var itemsArray =
            new double[rowsCount, colsCount];

        for (var j = 0; j < Count; j++)
        {
            var vectorTerms =
                _vectorList[j]
                    .IndexScalarPairs
                    .Where(pair => pair.Key < rowsCount);

            foreach (var (index, scalar) in vectorTerms)
                itemsArray[index, j] = scalar;
        }

        return itemsArray.ToMathNetDenseMatrix();
    }

    /// <summary>
    /// Gets the inner products matrix.
    /// </summary>
    /// <returns>The inner products matrix.</returns>
    public Matrix<double> GetInnerProductsMatrix()
    {
        var ipm = new double[Count, Count];

        for (var i = 0; i < Count; i++)
        {
            var v1 = _vectorList[i];

            ipm[i, i] = v1.SpSquared();

            for (var j = i + 1; j < Count; j++)
            {
                var ip = v1.Sp(_vectorList[j]);

                ipm[i, j] = ip;
                ipm[j, i] = ip;
            }
        }

        return ipm.ToMathNetDenseMatrix();
    }

    /// <summary>
    /// Gets the inner angles matrix.
    /// </summary>
    /// <returns>The inner angles matrix.</returns>
    public Matrix<double> GetInnerAnglesMatrix()
    {
        var ipm = new double[Count, Count];

        for (var i = 0; i < Count; i++)
        {
            var v1 = this[i];

            for (var j = i + 1; j < Count; j++)
            {
                var ip = v1.GetEuclideanAngle(this[j]).RadiansValue;

                ipm[i, j] = ip;
                ipm[j, i] = ip;
            }
        }

        return ipm.ToMathNetDenseMatrix();
    }

    /// <summary>
    /// Gets the inner angles in degrees matrix.
    /// </summary>
    /// <returns>The inner angles in degrees matrix.</returns>
    public Matrix<double> GetInnerAnglesInDegreesMatrix()
    {
        var ipm = new double[Count, Count];

        for (var i = 0; i < Count; i++)
        {
            var v1 = this[i];

            for (var j = i + 1; j < Count; j++)
            {
                var ip = v1.GetEuclideanAngle(this[j]).RadiansValue;

                ipm[i, j] = ip;
                ipm[j, i] = ip;
            }
        }

        return ipm.ToMathNetDenseMatrix();
    }
    
    /// <summary>
    /// Creates the computed outermorphism.
    /// </summary>
    /// <returns>The computed outermorphism.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaFloat64Outermorphism CreateComputedOutermorphism()
    {
        return this
            .Select(v => v.ToLinVector())
            .ToLinUnilinearMap()
            .ToOutermorphism(Processor);
    }

    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    public IEnumerator<XGaFloat64Vector> GetEnumerator()
    {
        return _vectorList.GetEnumerator();
    }

    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }

    /// <inheritdoc />
    public override string ToString()
    {
        var composer = new StringBuilder();

        composer
            .AppendLine("Free Frame {");

        foreach (var vector in _vectorList)
            composer.AppendLine(vector.ToString());

        composer
            .Append("}");

        return composer.ToString();
    }

}