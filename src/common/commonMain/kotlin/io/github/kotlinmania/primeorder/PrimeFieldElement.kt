package io.github.kotlinmania.primeorder

/**
 * Prime-order field element contract required by [PrimeCurveParams] and generic Weierstrass
 * point arithmetic.
 */
public interface PrimeFieldElement<F : PrimeFieldElement<F>> {
    /** Return `this + other` mod p. */
    public fun add(other: F): F

    /** Return `this - other` mod p. */
    public fun sub(other: F): F

    /** Return `this * other` mod p. */
    public fun mul(other: F): F

    /** Return `this * this` mod p. */
    public fun square(): F

    /** Return `-this` mod p. */
    public fun negate(): F

    /** Return `2 * this` mod p. */
    public fun double(): F = add(selfElement())

    /** Return the multiplicative inverse mod p, or `null` when zero. */
    public fun invert(): F?

    /** Return a square root in the field if `this` is a quadratic residue, or `null`. */
    public fun sqrt(): F?

    /** Return true when `this == 0`. */
    public fun isZero(): Boolean

    /** Return true when `this`'s canonical representative is odd. */
    public fun isOdd(): Boolean

    /** Encode in fixed big-endian byte representation. */
    public fun toBytes(): ByteArray

    /** Return `this` typed as `F`. */
    public fun selfElement(): F

    public operator fun plus(other: F): F = add(other)

    public operator fun minus(other: F): F = sub(other)

    public operator fun times(other: F): F = mul(other)

    public operator fun unaryMinus(): F = negate()
}
