package io.github.kotlinmania.primeorder

import io.github.kotlinmania.primeorder.affine.AffinePoint
import io.github.kotlinmania.primeorder.projective.ProjectivePoint
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFalse
import kotlin.test.assertNull
import kotlin.test.assertTrue

private class SmallField(
    val p: Int,
    raw: Int,
) : PrimeFieldElement<SmallField> {
    val v: Int = ((raw % p) + p) % p

    private fun wrap(x: Int) = SmallField(p, x)

    private fun powMod(
        base: Int,
        exp: Int,
    ): Int {
        var r = 1
        var b = base % p
        var e = exp
        while (e > 0) {
            if ((e and 1) == 1) r = (r * b) % p
            b = (b * b) % p
            e = e ushr 1
        }
        return r
    }

    override fun add(other: SmallField): SmallField = wrap(v + other.v)

    override fun sub(other: SmallField): SmallField = wrap(v - other.v)

    override fun mul(other: SmallField): SmallField = wrap(v * other.v)

    override fun square(): SmallField = wrap(v * v)

    override fun negate(): SmallField = wrap(-v)

    override fun invert(): SmallField? = if (v == 0) null else wrap(powMod(v, p - 2))

    override fun sqrt(): SmallField? {
        // Only called for primes p == 3 (mod 4) in test curves.
        val root = powMod(v, (p + 1) / 4)
        return if ((root * root) % p == v) wrap(root) else null
    }

    override fun isZero(): Boolean = v == 0

    override fun isOdd(): Boolean = (v and 1) == 1

    override fun toBytes(): ByteArray = byteArrayOf(v.toByte())

    override fun selfElement(): SmallField = this

    override fun equals(other: Any?): Boolean = other is SmallField && p == other.p && v == other.v

    override fun hashCode(): Int = 31 * p + v
}

private class SmallScalar(
    val n: Int,
    raw: Int,
) : PrimeScalar<SmallScalar> {
    val v: Int = ((raw % n) + n) % n

    private fun wrap(x: Int) = SmallScalar(n, x)

    private fun powMod(
        base: Int,
        exp: Int,
    ): Int {
        var r = 1
        var b = base % n
        var e = exp
        while (e > 0) {
            if ((e and 1) == 1) r = (r * b) % n
            b = (b * b) % n
            e = e ushr 1
        }
        return r
    }

    override fun add(other: SmallScalar): SmallScalar = wrap(v + other.v)

    override fun sub(other: SmallScalar): SmallScalar = wrap(v - other.v)

    override fun mul(other: SmallScalar): SmallScalar = wrap(v * other.v)

    override fun negate(): SmallScalar = wrap(-v)

    override fun invert(): SmallScalar? = if (v == 0) null else wrap(powMod(v, n - 2))

    override fun isZero(): Boolean = v == 0

    override fun isHigh(): Boolean = v > (n - 1) / 2

    override fun toBytes(): ByteArray = byteArrayOf(v.toByte())

    override fun bit(index: Int): Int = if (index in 0 until 8) (v ushr index) and 1 else 0

    override fun equals(other: Any?): Boolean = other is SmallScalar && n == other.n && v == other.v

    override fun hashCode(): Int = 31 * n + v
}

private fun makeTestCurve(
    p: Int,
    a: Int,
    b: Int,
    n: Int,
    gx: Int,
    gy: Int,
    kind: EquationKind,
): PrimeCurveParams<SmallField, SmallScalar> =
    object : PrimeCurveParams<SmallField, SmallScalar> {
        override val fieldZero = SmallField(p, 0)
        override val fieldOne = SmallField(p, 1)
        override val scalarZero = SmallScalar(n, 0)
        override val scalarOne = SmallScalar(n, 1)
        override val equationA = SmallField(p, a)
        override val equationB = SmallField(p, b)
        override val equationB3 = SmallField(p, 3 * b)
        override val generatorX = SmallField(p, gx)
        override val generatorY = SmallField(p, gy)
        override val fieldByteSize = 1
        override val scalarByteSize = 1
        override val orderBitLength = 7
        override val orderBytes = byteArrayOf(n.toByte())
        override val equationKind = kind

        override fun fieldFromBytes(bytes: ByteArray): SmallField? {
            if (bytes.size != 1) return null
            val x = bytes[0].toInt() and 0xFF
            return if (x < p) SmallField(p, x) else null
        }

        override fun fieldFromU64(value: ULong): SmallField = SmallField(p, value.toInt())

        override fun scalarFromBytes(bytes: ByteArray): SmallScalar? {
            if (bytes.size != 1) return null
            val s = bytes[0].toInt() and 0xFF
            return if (s < n) SmallScalar(n, s) else null
        }

        override fun scalarFromBytesReduced(bytes: ByteArray): SmallScalar {
            var acc = 0
            for (byte in bytes) {
                acc = ((acc shl 8) or (byte.toInt() and 0xFF)) % n
            }
            return SmallScalar(n, acc)
        }
    }

public class PrimeorderPointTests {
    private val minusThreeCurve = makeTestCurve(107, 104, 5, 101, 1, 18, EquationKind.MINUS_THREE)
    private val zeroCurve = makeTestCurve(127, 0, 3, 127, 1, 2, EquationKind.ZERO)
    private val genericCurve = makeTestCurve(107, 5, 2, 103, 3, 30, EquationKind.GENERIC)

    private fun verifyCurveGroupLaws(
        params: PrimeCurveParams<SmallField, SmallScalar>,
        n: Int,
        expected2: Pair<Int, Int>,
        expected5: Pair<Int, Int>,
    ) {
        val g = ProjectivePoint.generator(params)
        val gAff = AffinePoint.generator(params)
        val id = ProjectivePoint.identity(params)

        assertTrue(id.isIdentity())
        assertTrue(AffinePoint.identity(params).isIdentity())
        assertEquals(g, g + id)
        assertEquals(g, id + g)
        assertEquals(id, id + id)
        assertEquals(id, g + (-g))
        assertEquals(id, g + (-gAff))
        assertEquals(g.double(), g + g)
        assertEquals(g.double(), g + gAff)

        val p2 = g.double().toAffine()
        assertEquals(expected2.first, p2.x.v)
        assertEquals(expected2.second, p2.y.v)

        val p5 = (g * SmallScalar(n, 5)).toAffine()
        assertEquals(expected5.first, p5.x.v)
        assertEquals(expected5.second, p5.y.v)

        // [n]G == O and [n-1]G == -G
        assertTrue((g * SmallScalar(n, n)).isIdentity())
        assertEquals((-g).toAffine(), (g * SmallScalar(n, n - 1)).toAffine())

        // lincomb: 2G + 3G == 5G
        val combo =
            ProjectivePoint.lincomb(
                params,
                listOf(
                    g to SmallScalar(n, 2),
                    g.double() to SmallScalar(n, 1),
                    g to SmallScalar(n, 1),
                ),
            )
        assertEquals(p5, combo.toAffine())

        // SEC1 compressed and uncompressed roundtrip
        val compressed = p5.toSec1Bytes(compress = true)
        val uncompressed = p5.toSec1Bytes(compress = false)
        assertEquals(1 + params.fieldByteSize, compressed.size)
        assertEquals(1 + 2 * params.fieldByteSize, uncompressed.size)
        assertEquals(p5, AffinePoint.fromSec1Bytes(params, compressed))
        assertEquals(p5, AffinePoint.fromSec1Bytes(params, uncompressed))
        assertEquals(AffinePoint.identity(params), AffinePoint.fromSec1Bytes(params, byteArrayOf(0x00)))

        // Reject off-curve point
        val badSec1 = uncompressed.copyOf().apply { this[lastIndex] = ((this[lastIndex].toInt() + 1) and 0x7F).toByte() }
        assertNull(AffinePoint.fromSec1Bytes(params, badSec1))
        assertFalse(p5.isIdentity())
    }

    @Test
    public fun testEquationAIsMinusThreeCompleteArithmetic() {
        verifyCurveGroupLaws(minusThreeCurve, 101, 105 to 89, 84 to 31)
    }

    @Test
    public fun testEquationAIsZeroCompleteArithmetic() {
        verifyCurveGroupLaws(zeroCurve, 127, 70 to 105, 73 to 107)
    }

    @Test
    public fun testEquationAIsGenericCompleteArithmetic() {
        verifyCurveGroupLaws(genericCurve, 103, 29 to 56, 66 to 76)
    }
}
