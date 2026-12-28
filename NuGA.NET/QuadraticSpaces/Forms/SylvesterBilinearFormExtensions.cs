using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;

namespace NuGA.NET.QuadraticSpaces.Forms;

/// <summary>The operations of bilinear forms whose result is a subspace or a bivector of a <see cref="SylvesterQuadraticSpace"/>.</summary>
public static class SylvesterBilinearFormExtensions
{
    /// <summary>The subspace of all x with b(y, x) = 0 for all y, with weight 1. It is the scalar 1 if there is none.</summary>
    /// <remarks>
    /// The radical of the transposed form is the one of the first argument. Both are equal for symmetric and skew forms.
    /// </remarks>
    public static SylvesterSubspace Radical(this BilinearForm<SylvesterQuadraticSpace> form)
        => BilinearForm.Radical<SylvesterQuadraticSpace, SylvesterSubspace, SylvesterBivector, SylvesterSimilitude>(form);

    /// <summary>The subspace of all y with b(x, y) = 0 for all x of a subspace, with weight 1.</summary>
    public static SylvesterSubspace OrthogonalComplement(this BilinearForm<SylvesterQuadraticSpace> form, SylvesterSubspace subspace)
        => BilinearForm.OrthogonalComplement(form, subspace);

    /// <summary>The bivector B with x·(B·y) equal to the skew part of the form.</summary>
    /// <exception cref="InvalidOperationException">The metric is degenerate.</exception>
    public static SylvesterBivector ToBivector(this BilinearForm<SylvesterQuadraticSpace> form) => form.ToOperator().SkewBivector();

    /// <summary>The outer product of <paramref name="count"/> axes in a row, for example of those with equal values.</summary>
    public static SylvesterSubspace Subspace(this PrincipalAxes<SylvesterQuadraticSpace> axes, int first, int count = 1)
        => axes.Space.Subspace(axes.GetVectors(first, count));
}
