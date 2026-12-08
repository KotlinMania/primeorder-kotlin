// port-lint: source projective.rs
package io.github.kotlinmania.primeorder.projective

import io.github.kotlinmania.primeorder.PrimeCurveParams
import io.github.kotlinmania.primeorder.PrimeFieldElement
import io.github.kotlinmania.primeorder.PrimeScalar
import io.github.kotlinmania.primeorder.affine.AffinePoint
import io.github.kotlinmania.primeorder.pointarithmetic.PointArithmetic
import io.github.kotlinmania.primeorder.tables.lookup.LookupTable
import io.github.kotlinmania.primeorder.tables.radix16.Radix16Decomposition

/**
 * Point on a prime-order Weierstrass curve in homogeneous projective coordinates `(X : Y : Z)`.
 */
public class ProjectivePoint<F : PrimeFieldElement<F>, S : PrimeScalar<S>>(
    public val params: PrimeCurveParams<F, S>,
    public val x: F,
    public val y: F,
    public val z: F,
) {
    /** Return true if this is the point at infinity (`Z == 0`). */
    public fun isIdentity(): Boolean = z.isZero()

    /** Convert this projective point to affine coordinates. */
    public fun toAffine(): AffinePoint<F, S> {
        val zInv = z.invert() ?: return AffinePoint.identity(params)
        return AffinePoint(params, x * zInv, y * zInv, infinity = false)
    }

    /** Return `-this`. */
    public fun negate(): ProjectivePoint<F, S> = ProjectivePoint(params, x, -y, z)

    public operator fun unaryMinus(): ProjectivePoint<F, S> = negate()

    /** Return `this + other` using complete Renes-Costello-Batina addition. */
    public fun add(other: ProjectivePoint<F, S>): ProjectivePoint<F, S> =
        PointArithmetic.forCurve(params).add(this, other)

    public operator fun plus(other: ProjectivePoint<F, S>): ProjectivePoint<F, S> = add(other)

    /** Return `this + other` using mixed addition. */
    public fun addMixed(other: AffinePoint<F, S>): ProjectivePoint<F, S> =
        PointArithmetic.forCurve(params).addMixed(this, other)

    public operator fun plus(other: AffinePoint<F, S>): ProjectivePoint<F, S> = addMixed(other)

    /** Return `this - other`. */
    public fun sub(other: ProjectivePoint<F, S>): ProjectivePoint<F, S> = add(other.negate())

    public operator fun minus(other: ProjectivePoint<F, S>): ProjectivePoint<F, S> = sub(other)

    /** Return `this - other`. */
    public fun subMixed(other: AffinePoint<F, S>): ProjectivePoint<F, S> = addMixed(other.negate())

    public operator fun minus(other: AffinePoint<F, S>): ProjectivePoint<F, S> = subMixed(other)

    /** Return `this + this` using exception-free doubling. */
    public fun double(): ProjectivePoint<F, S> = PointArithmetic.forCurve(params).double(this)

    /** Return `[scalar] * this` via constant-time signed radix-16 windowing. */
    public fun mul(scalar: S): ProjectivePoint<F, S> {
        val table = LookupTable.new(this)
        val digits = Radix16Decomposition.new(scalar)
        return lincombInternal(params, listOf(table), listOf(digits))
    }

    public operator fun times(scalar: S): ProjectivePoint<F, S> = mul(scalar)

    /** Encode to SEC1 bytes by converting to affine coordinates. */
    public fun toSec1Bytes(compress: Boolean = false): ByteArray = toAffine().toSec1Bytes(compress)

    override fun equals(other: Any?): Boolean {
        if (this === other) return true
        if (other !is ProjectivePoint<*, *>) return false
        val idA = z.isZero()
        val idB = other.z.isZero()
        if (idA != idB) return false
        if (idA) return true
        @Suppress("UNCHECKED_CAST")
        val o = other as ProjectivePoint<F, S>
        return (x * o.z) == (o.x * z) && (y * o.z) == (o.y * z)
    }

    override fun hashCode(): Int = toAffine().hashCode()

    override fun toString(): String =
        if (isIdentity()) "ProjectivePoint(IDENTITY)" else "ProjectivePoint(x=$x, y=$y, z=$z)"

    public companion object {
        public fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> identity(
            params: PrimeCurveParams<F, S>,
        ): ProjectivePoint<F, S> = ProjectivePoint(params, params.fieldZero, params.fieldOne, params.fieldZero)

        public fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> generator(
            params: PrimeCurveParams<F, S>,
        ): ProjectivePoint<F, S> = ProjectivePoint(params, params.generatorX, params.generatorY, params.fieldOne)

        public fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> fromAffine(
            p: AffinePoint<F, S>,
        ): ProjectivePoint<F, S> {
            val proj = ProjectivePoint(p.params, p.x, p.y, p.params.fieldOne)
            return conditionalSelect(proj, identity(p.params), p.isIdentity())
        }

        public fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> conditionalSelect(
            a: ProjectivePoint<F, S>,
            b: ProjectivePoint<F, S>,
            chooseB: Boolean,
        ): ProjectivePoint<F, S> =
            ProjectivePoint(
                params = a.params,
                x = a.params.selectField(a.x, b.x, chooseB),
                y = a.params.selectField(a.y, b.y, chooseB),
                z = a.params.selectField(a.z, b.z, chooseB),
            )

        /**
         * Compute linear combination `sum(point_i * scalar_i)` via simultaneous radix-16 windowing.
         */
        public fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> lincomb(
            params: PrimeCurveParams<F, S>,
            terms: List<Pair<ProjectivePoint<F, S>, S>>,
        ): ProjectivePoint<F, S> {
            if (terms.isEmpty()) return identity(params)
            val tables = terms.map { LookupTable.new(it.first) }
            val digits = terms.map { Radix16Decomposition.new(it.second) }
            return lincombInternal(params, tables, digits)
        }

        private fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> lincombInternal(
            params: PrimeCurveParams<F, S>,
            tables: List<LookupTable<F, S>>,
            digits: List<Radix16Decomposition>,
        ): ProjectivePoint<F, S> {
            val d = digits.first().size
            var q = identity(params)
            for (k in tables.indices) {
                q += tables[k].select(digits[k][d - 1])
            }
            for (i in (d - 2) downTo 0) {
                repeat(4) {
                    q = q.double()
                }
                for (k in tables.indices) {
                    q += tables[k].select(digits[k][i])
                }
            }
            return q
        }
    }
}
