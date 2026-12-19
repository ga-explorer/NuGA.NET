# Float64 conformal space (CGA)

`XGaFloat64ConformalSpace.Create(n)` models Euclidean space R^(n-2) inside the conformal algebra
with basis vector 0 squaring to -1 and basis vector 1 squaring to +1. The Euclidean basis vectors
are stored at indices 2, 3, ...

* origin `o = (e0 - e1) / 2`, infinity `∞ = e0 + e1`, `o · ∞ = -1`;
* point `P = x + ½ x² ∞ + o` (`CreateIpnsPoint`), a null vector with `P · Q = -½ |p - q|²`;
* sphere `S = c + ½ (c² - r²) ∞ + o` (`CreateIpnsHyperSphere`), `S · P = 0` for points on it;
* plane `Π = n + δ ∞` (`CreateIpnsHyperPlane`);
* OPNS rounds, flats, spheres and planes are outer products of points (and ∞).

Decoders (`GetPosition`, `GetCenter`, `GetRadiusSquared`, `GetNormal`) divide by the weight
`-∞ · X`, so scaled elements decode to the same geometry. `GetDistance` returns the **squared**
Euclidean distance between two points (from `-2 P · Q`).

The IPNS/OPNS class names follow the usual convention: IPNS (inner product null space) elements
represent a geometry by `X · P = 0`, OPNS (outer product null space) elements by `X ∧ P = 0`.
