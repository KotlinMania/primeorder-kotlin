package io.github.kotlinmania.primeorder

/**
 * Scalar field element contract (modulo group order `n`) used for elliptic curve point
 * multiplication and linear combinations.
 */
public interface PrimeScalar<S : PrimeScalar<S>> {
    /** Return `this + other` mod n. */
    public fun add(other: S): S

    /** Return `this - other` mod n. */
    public fun sub(other: S): S

    /** Return `this * other` mod n. */
    public fun mul(other: S): S

    /** Return `-this` mod n. */
    public fun negate(): S

    /** Return the multiplicative inverse mod n, or `null` when zero. */
    public fun invert(): S?

    /** Return true when `this == 0`. */
    public fun isZero(): Boolean

    /** Return true when `this > (n - 1) / 2` (high-S). */
    public fun isHigh(): Boolean

    /** Encode in fixed big-endian byte representation. */
    public fun toBytes(): ByteArray

    /** Return bit [index] (0 = LSB) as `0` or `1`. */
    public fun bit(index: Int): Int

    public operator fun plus(other: S): S = add(other)

    public operator fun minus(other: S): S = sub(other)

    public operator fun times(other: S): S = mul(other)

    public operator fun unaryMinus(): S = negate()
}
