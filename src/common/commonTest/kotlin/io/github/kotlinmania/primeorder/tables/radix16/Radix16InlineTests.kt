// port-lint: tests tables/radix16.rs
package io.github.kotlinmania.primeorder.tables.radix16

import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

public class Radix16InlineTests {
    private fun assertDigitsInRange(d: Radix16Decomposition) {
        for (i in 0 until d.size) {
            val digit = d[i]
            assertTrue(digit in -8..8, "digit[$i] = $digit")
        }
    }

    @Test
    public fun digitRange() {
        val d = Radix16Decomposition.fromBeBytes(ByteArray(32) { 0xab.toByte() })
        assertDigitsInRange(d)
    }

    @Test
    public fun p224PaddedUintIgnoresHighPrefix() {
        val bytes = ByteArray(32) { 0xff.toByte() }
        bytes.fill(0, 4, 32)
        bytes[31] = 2
        val d = Radix16Decomposition.fromBeBytes(bytes, 28)
        assertEquals(2, d[0])
        assertDigitsInRange(d)
        for (i in 1 until 57) {
            assertEquals(0, d[i])
        }
    }

    @Test
    public fun p521PaddedUintIgnoresHighPrefix() {
        val bytes = ByteArray(72) { 0xff.toByte() }
        bytes.fill(0, 6, 72)
        bytes[71] = 3
        val d = Radix16Decomposition.fromBeBytes(bytes, 66)
        assertEquals(3, d[0])
        assertDigitsInRange(d)
        for (i in 1 until 133) {
            assertEquals(0, d[i])
        }
    }

    @Test
    public fun reconstruction() {
        val bytes =
            byteArrayOf(
                0x01,
                0x23,
                0x45,
                0x67,
                0x89.toByte(),
                0xab.toByte(),
                0xcd.toByte(),
                0xef.toByte(),
            )
        val d = Radix16Decomposition.fromBeBytes(bytes)
        var acc = 0L
        var radix = 1L
        for (i in 0 until 17) {
            acc += d[i].toLong() * radix
            radix *= 16L
        }
        var expected = 0L
        for (b in bytes) {
            expected = (expected shl 8) or (b.toLong() and 0xFFL)
        }
        assertEquals(expected, acc)
    }

    @Test
    public fun zeroScalar() {
        val d = Radix16Decomposition.fromBeBytes(ByteArray(32))
        for (i in 0 until 65) {
            assertEquals(0, d[i])
        }
    }
}
