// port-lint: source tables/lookup.rs
package io.github.kotlinmania.primeorder.tables.lookup

import io.github.kotlinmania.primeorder.PrimeFieldElement
import io.github.kotlinmania.primeorder.PrimeScalar
import io.github.kotlinmania.primeorder.projective.ProjectivePoint

private const val LUT_SIZE: Int = 8

/**
 * Lookup table containing precomputed values `[p, 2p, 3p, ..., 8p]`.
 */
public class LookupTable<F : PrimeFieldElement<F>, S : PrimeScalar<S>> private constructor(
    private val identity: ProjectivePoint<F, S>,
    private val points: List<ProjectivePoint<F, S>>,
) {
    /**
     * Given `-8 <= x <= 8`, returns `x * p` in constant time over the lookup entries.
     */
    public fun select(x: Int): ProjectivePoint<F, S> {
        require(x in -8..8) { "Radix-16 digit out of range: $x" }
        val xmask = x shr 31
        val xabs = (x + xmask) xor xmask

        var t = identity
        for (j in 1..LUT_SIZE) {
            t = ProjectivePoint.conditionalSelect(t, points[j - 1], xabs == j)
        }
        val negMask = (xmask and 1) == 1
        return ProjectivePoint.conditionalSelect(t, -t, negMask)
    }

    /**
     * Given `-8 <= x <= 8`, returns `x * p` in variable time.
     */
    public fun selectVartime(x: Int): ProjectivePoint<F, S> {
        require(x in -8..8) { "Radix-16 digit out of range: $x" }
        val xabs = if (x < 0) -x else x
        val t = if (xabs == 0) identity else points[xabs - 1]
        return if (x < 0) -t else t
    }

    public companion object {
        public const val SIZE: Int = LUT_SIZE

        public fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> new(
            p: ProjectivePoint<F, S>,
        ): LookupTable<F, S> {
            val pts = ArrayList<ProjectivePoint<F, S>>(LUT_SIZE)
            pts.add(p)
            for (j in 0 until LUT_SIZE - 1) {
                pts.add(p + pts[j])
            }
            return LookupTable(ProjectivePoint.identity(p.params), pts)
        }
    }
}
