package io.github.kotlinmania.primeorder

/**
 * Curve equation specialization controlling complete Renes-Costello-Batina addition/doubling
 * formulas.
 */
public enum class EquationKind {
    /** Short Weierstrass curve with `a = -3` (e.g., NIST P-256, P-384, P-521). */
    MINUS_THREE,

    /** Short Weierstrass curve with `a = 0` (e.g., secp256k1). */
    ZERO,

    /** Arbitrary short Weierstrass `a` coefficient. */
    GENERIC,
}

/**
 * Parameters for elliptic curves of prime order described by `y^2 = x^3 + a*x + b`.
 */
public interface PrimeCurveParams<F : PrimeFieldElement<F>, S : PrimeScalar<S>> {
    public val fieldZero: F
    public val fieldOne: F
    public val scalarZero: S
    public val scalarOne: S

    /** Coefficient `a` in the curve equation. */
    public val equationA: F

    /** Coefficient `b` in the curve equation. */
    public val equationB: F

    /** Precomputed `3 * b` in the base field. */
    public val equationB3: F

    /** Generator point's affine x-coordinate. */
    public val generatorX: F

    /** Generator point's affine y-coordinate. */
    public val generatorY: F

    /** Serialized byte length of a base field element (e.g., 32, 48, 66). */
    public val fieldByteSize: Int

    /** Serialized byte length of a scalar element. */
    public val scalarByteSize: Int

    /** Bit length of group order `n` (e.g., 256, 384, 521). */
    public val orderBitLength: Int

    /** Group order `n` in big-endian bytes of length [scalarByteSize]. */
    public val orderBytes: ByteArray

    /** Equation specialization governing point arithmetic formulas. */
    public val equationKind: EquationKind

    /** Decode a canonical base field element in `[0, p - 1]`, or `null` if out of range / wrong length. */
    public fun fieldFromBytes(bytes: ByteArray): F?

    /** Construct a base field element from an unsigned 64-bit integer. */
    public fun fieldFromU64(value: ULong): F

    /** Decode a canonical scalar in `[0, n - 1]`, or `null` if out of range / wrong length. */
    public fun scalarFromBytes(bytes: ByteArray): S?

    /** Convert big-endian bytes into a scalar reduced modulo `n` (with FIPS 186-4 truncation if wider than [orderBitLength]). */
    public fun scalarFromBytesReduced(bytes: ByteArray): S

    /** Conditional selection on field elements (constant-time friendly). */
    public fun selectField(
        a: F,
        b: F,
        chooseB: Boolean,
    ): F = if (chooseB) b else a

    /** Conditional selection on scalar elements (constant-time friendly). */
    public fun selectScalar(
        a: S,
        b: S,
        chooseB: Boolean,
    ): S = if (chooseB) b else a
}
