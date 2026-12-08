// port-lint: source affine.rs
package io.github.kotlinmania.primeorder.affine

import io.github.kotlinmania.primeorder.PrimeCurveParams
import io.github.kotlinmania.primeorder.PrimeFieldElement
import io.github.kotlinmania.primeorder.PrimeScalar
import io.github.kotlinmania.primeorder.projective.ProjectivePoint

/**
 * Point on a prime-order Weierstrass curve in affine coordinates `(x, y)` or point at infinity.
 */
public class AffinePoint<F : PrimeFieldElement<F>, S : PrimeScalar<S>>(
    public val params: PrimeCurveParams<F, S>,
    public val x: F,
    public val y: F,
    private val infinity: Boolean = false,
) {
    /** Return true if this is the point at infinity (additive identity). */
    public fun isIdentity(): Boolean = infinity

    /** Return `-this`. */
    public fun negate(): AffinePoint<F, S> =
        if (infinity) this else AffinePoint(params, x, -y, false)

    public operator fun unaryMinus(): AffinePoint<F, S> = negate()

    /** Convert to projective coordinates. */
    public fun toProjective(): ProjectivePoint<F, S> = ProjectivePoint.fromAffine(this)

    /** Scalar multiplication `[scalar] * this`. */
    public fun mul(scalar: S): ProjectivePoint<F, S> = toProjective().mul(scalar)

    public operator fun times(scalar: S): ProjectivePoint<F, S> = mul(scalar)

    /** Encode in SEC1 format (`0x00` for identity, `0x02`/`0x03 || x` if compressed, `0x04 || x || y` if uncompressed). */
    public fun toSec1Bytes(compress: Boolean = false): ByteArray {
        if (infinity) return byteArrayOf(0x00)
        val xb = x.toBytes()
        if (compress) {
            val out = ByteArray(1 + xb.size)
            out[0] = if (y.isOdd()) 0x03.toByte() else 0x02.toByte()
            xb.copyInto(out, destinationOffset = 1)
            return out
        }
        val yb = y.toBytes()
        val out = ByteArray(1 + xb.size + yb.size)
        out[0] = 0x04.toByte()
        xb.copyInto(out, destinationOffset = 1)
        yb.copyInto(out, destinationOffset = 1 + xb.size)
        return out
    }

    override fun equals(other: Any?): Boolean {
        if (this === other) return true
        if (other !is AffinePoint<*, *>) return false
        if (infinity != other.infinity) return false
        if (infinity) return true
        return x == other.x && y == other.y
    }

    override fun hashCode(): Int {
        if (infinity) return 1
        var result = x.hashCode()
        result = 31 * result + y.hashCode()
        return result
    }

    override fun toString(): String =
        if (infinity) "AffinePoint(IDENTITY)" else "AffinePoint(x=$x, y=$y)"

    public companion object {
        public fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> identity(
            params: PrimeCurveParams<F, S>,
        ): AffinePoint<F, S> = AffinePoint(params, params.fieldZero, params.fieldZero, infinity = true)

        public fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> generator(
            params: PrimeCurveParams<F, S>,
        ): AffinePoint<F, S> = AffinePoint(params, params.generatorX, params.generatorY, infinity = false)

        public fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> conditionalSelect(
            a: AffinePoint<F, S>,
            b: AffinePoint<F, S>,
            chooseB: Boolean,
        ): AffinePoint<F, S> =
            AffinePoint(
                params = a.params,
                x = a.params.selectField(a.x, b.x, chooseB),
                y = a.params.selectField(a.y, b.y, chooseB),
                infinity = if (chooseB) b.infinity else a.infinity,
            )

        /**
         * Construct an affine point from canonical big-endian `(xBytes, yBytes)`, returning `null`
         * if either coordinate is out of range or the point does not satisfy `y^2 = x^3 + a*x + b`.
         */
        public fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> fromCoordinates(
            params: PrimeCurveParams<F, S>,
            xBytes: ByteArray,
            yBytes: ByteArray,
        ): AffinePoint<F, S>? {
            val x = params.fieldFromBytes(xBytes) ?: return null
            val y = params.fieldFromBytes(yBytes) ?: return null
            val lhs = y.square()
            val rhs = (x.square() * x) + (params.equationA * x) + params.equationB
            return if (lhs == rhs) AffinePoint(params, x, y, infinity = false) else null
        }

        /**
         * Decompress a point from its x-coordinate [xBytes] and parity bit [yIsOdd].
         */
        public fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> decompress(
            params: PrimeCurveParams<F, S>,
            xBytes: ByteArray,
            yIsOdd: Boolean,
        ): AffinePoint<F, S>? {
            val x = params.fieldFromBytes(xBytes) ?: return null
            val alpha = (x.square() * x) + (params.equationA * x) + params.equationB
            val beta = alpha.sqrt() ?: return null
            val y = params.selectField(-beta, beta, beta.isOdd() == yIsOdd)
            return AffinePoint(params, x, y, infinity = false)
        }

        /**
         * Decode a SEC1-encoded point (`0x00`, `0x02/0x03 || x`, or `0x04 || x || y`).
         */
        public fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> fromSec1Bytes(
            params: PrimeCurveParams<F, S>,
            bytes: ByteArray,
        ): AffinePoint<F, S>? {
            if (bytes.isEmpty()) return null
            val len = params.fieldByteSize
            return when (val tag = bytes[0].toInt() and 0xFF) {
                0x00 -> if (bytes.size == 1) identity(params) else null
                0x02, 0x03 -> {
                    if (bytes.size != 1 + len) return null
                    val xBytes = bytes.copyOfRange(1, 1 + len)
                    decompress(params, xBytes, yIsOdd = tag == 0x03)
                }
                0x04 -> {
                    if (bytes.size != 1 + 2 * len) return null
                    val xBytes = bytes.copyOfRange(1, 1 + len)
                    val yBytes = bytes.copyOfRange(1 + len, 1 + 2 * len)
                    fromCoordinates(params, xBytes, yBytes)
                }
                else -> null
            }
        }
    }
}
