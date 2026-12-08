// port-lint: source tables/radix16.rs
package io.github.kotlinmania.primeorder.tables.radix16

import io.github.kotlinmania.primeorder.PrimeScalar

/**
 * Signed radix-16 decomposition of a scalar into digits in `[-8, 8]`.
 *
 * `digits[0]` is the least significant nibble; `digits[lastIndex]` absorbs carry.
 */
public class Radix16Decomposition private constructor(
    public val digits: IntArray,
) {
    public val size: Int
        get() = digits.size

    public operator fun get(index: Int): Int = digits[index]

    public companion object {
        /**
         * Decompose a scalar represented by big-endian [bytes] of length [byteLen] into
         * `2 * byteLen + 1` signed radix-16 digits in `[-8, 8]`.
         */
        public fun fromBeBytes(
            bytes: ByteArray,
            byteLen: Int = bytes.size,
        ): Radix16Decomposition {
            require(bytes.size >= byteLen) { "Input bytes (${bytes.size}) shorter than byteLen ($byteLen)" }
            val len = 2 * byteLen + 1
            val digits = IntArray(len)

            for (i in 0 until byteLen) {
                val b = bytes[bytes.size - 1 - i].toInt() and 0xFF
                val lo = b and 0x0F
                val hi = (b ushr 4) and 0x0F
                digits[2 * i] = lo
                digits[2 * i + 1] = hi
            }

            for (i in 0 until len - 1) {
                val carry = (digits[i] + 8) shr 4
                digits[i] -= carry shl 4
                digits[i + 1] += carry
            }

            return Radix16Decomposition(digits)
        }

        public fun <S : PrimeScalar<S>> new(scalar: S): Radix16Decomposition {
            val bytes = scalar.toBytes()
            return fromBeBytes(bytes, bytes.size)
        }
    }
}
