// port-lint: source point_arithmetic.rs
package io.github.kotlinmania.primeorder.pointarithmetic

import io.github.kotlinmania.primeorder.EquationKind
import io.github.kotlinmania.primeorder.PrimeCurveParams
import io.github.kotlinmania.primeorder.PrimeFieldElement
import io.github.kotlinmania.primeorder.PrimeScalar
import io.github.kotlinmania.primeorder.affine.AffinePoint
import io.github.kotlinmania.primeorder.projective.ProjectivePoint

/**
 * Elliptic point arithmetic implementation optimized for different short Weierstrass curve
 * equations (`y^2 = x^3 + a*x + b`).
 */
public sealed class PointArithmetic {
    public abstract fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> add(
        lhs: ProjectivePoint<F, S>,
        rhs: ProjectivePoint<F, S>,
    ): ProjectivePoint<F, S>

    public abstract fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> addMixed(
        lhs: ProjectivePoint<F, S>,
        rhs: AffinePoint<F, S>,
    ): ProjectivePoint<F, S>

    public abstract fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> double(
        point: ProjectivePoint<F, S>,
    ): ProjectivePoint<F, S>

    public companion object {
        public fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> forCurve(
            params: PrimeCurveParams<F, S>,
        ): PointArithmetic =
            when (params.equationKind) {
                EquationKind.MINUS_THREE -> EquationAIsMinusThree
                EquationKind.ZERO -> EquationAIsZero
                EquationKind.GENERIC -> EquationAIsGeneric
            }
    }
}

/**
 * Complete addition and exception-free doubling for curves with generic `a`
 * (Renes-Costello-Batina 2015 Algorithms 1, 2, 3).
 */
public data object EquationAIsGeneric : PointArithmetic() {
    override fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> add(
        lhs: ProjectivePoint<F, S>,
        rhs: ProjectivePoint<F, S>,
    ): ProjectivePoint<F, S> {
        val params = lhs.params
        val a = params.equationA
        val b3 = params.equationB3

        var t0 = lhs.x * rhs.x // 1
        var t1 = lhs.y * rhs.y // 2
        var t2 = lhs.z * rhs.z // 3
        var t3 = lhs.x + lhs.y // 4
        var t4 = rhs.x + rhs.y // 5
        t3 *= t4 // 6
        t4 = t0 + t1 // 7
        t3 -= t4 // 8
        t4 = lhs.x + lhs.z // 9
        var t5 = rhs.x + rhs.z // 10
        t4 *= t5 // 11
        t5 = t0 + t2 // 12
        t4 -= t5 // 13
        t5 = lhs.y + lhs.z // 14
        var x3 = rhs.y + rhs.z // 15
        t5 *= x3 // 16
        x3 = t1 + t2 // 17
        t5 -= x3 // 18
        var z3 = a * t4 // 19
        x3 = b3 * t2 // 20
        z3 = x3 + z3 // 21
        x3 = t1 - z3 // 22
        z3 = t1 + z3 // 23
        var y3 = x3 * z3 // 24
        t1 = t0 + t0 // 25
        t1 += t0 // 26
        t2 = a * t2 // 27
        t4 = b3 * t4 // 28
        t1 += t2 // 29
        t2 = t0 - t2 // 30
        t2 = a * t2 // 31
        t4 += t2 // 32
        t0 = t1 * t4 // 33
        y3 += t0 // 34
        t0 = t5 * t4 // 35
        x3 = t3 * x3 // 36
        x3 -= t0 // 37
        t0 = t3 * t1 // 38
        z3 = t5 * z3 // 39
        z3 += t0 // 40

        return ProjectivePoint(params, x3, y3, z3)
    }

    override fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> addMixed(
        lhs: ProjectivePoint<F, S>,
        rhs: AffinePoint<F, S>,
    ): ProjectivePoint<F, S> {
        val params = lhs.params
        val a = params.equationA
        val b3 = params.equationB3

        var t0 = lhs.x * rhs.x // 1
        var t1 = lhs.y * rhs.y // 2
        var t3 = rhs.x + rhs.y // 3
        var t4 = lhs.x + lhs.y // 4
        t3 *= t4 // 5
        t4 = t0 + t1 // 6
        t3 -= t4 // 7
        t4 = rhs.x * lhs.z // 8
        t4 += lhs.x // 9
        var t5 = rhs.y * lhs.z // 10
        t5 += lhs.y // 11
        var z3 = a * t4 // 12
        var x3 = b3 * lhs.z // 13
        z3 = x3 + z3 // 14
        x3 = t1 - z3 // 15
        z3 = t1 + z3 // 16
        var y3 = x3 * z3 // 17
        t1 = t0 + t0 // 18
        t1 += t0 // 19
        var t2 = a * lhs.z // 20
        t4 = b3 * t4 // 21
        t1 += t2 // 22
        t2 = t0 - t2 // 23
        t2 = a * t2 // 24
        t4 += t2 // 25
        t0 = t1 * t4 // 26
        y3 += t0 // 27
        t0 = t5 * t4 // 28
        x3 = t3 * x3 // 29
        x3 -= t0 // 30
        t0 = t3 * t1 // 31
        z3 = t5 * z3 // 32
        z3 += t0 // 33

        val isId = rhs.isIdentity()
        return ProjectivePoint(
            params,
            params.selectField(x3, lhs.x, isId),
            params.selectField(y3, lhs.y, isId),
            params.selectField(z3, lhs.z, isId),
        )
    }

    override fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> double(
        point: ProjectivePoint<F, S>,
    ): ProjectivePoint<F, S> {
        val params = point.params
        val a = params.equationA
        val b3 = params.equationB3

        var t0 = point.x.square() // 1
        val t1 = point.y.square() // 2
        var t2 = point.z.square() // 3
        var t3 = point.x * point.y // 4
        t3 += t3 // 5
        var z3 = point.x * point.z // 6
        z3 += z3 // 7
        var x3 = a * z3 // 8
        var y3 = b3 * t2 // 9
        y3 = x3 + y3 // 10
        x3 = t1 - y3 // 11
        y3 = t1 + y3 // 12
        y3 = x3 * y3 // 13
        x3 = t3 * x3 // 14
        z3 = b3 * z3 // 15
        t2 = a * t2 // 16
        t3 = t0 - t2 // 17
        t3 = a * t3 // 18
        t3 += z3 // 19
        z3 = t0 + t0 // 20
        t0 = z3 + t0 // 21
        t0 += t2 // 22
        t0 *= t3 // 23
        y3 += t0 // 24
        t2 = point.y * point.z // 25
        t2 += t2 // 26
        t0 = t2 * t3 // 27
        x3 -= t0 // 28
        z3 = t2 * t1 // 29
        z3 += z3 // 30
        z3 += z3 // 31

        return ProjectivePoint(params, x3, y3, z3)
    }
}

/**
 * Complete addition and exception-free doubling for curves with `a = -3`
 * (Renes-Costello-Batina 2015 Algorithms 4, 5, 6).
 */
public data object EquationAIsMinusThree : PointArithmetic() {
    override fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> add(
        lhs: ProjectivePoint<F, S>,
        rhs: ProjectivePoint<F, S>,
    ): ProjectivePoint<F, S> {
        val params = lhs.params
        val b = params.equationB

        val xx = lhs.x * rhs.x // 1
        val yy = lhs.y * rhs.y // 2
        val zz = lhs.z * rhs.z // 3
        val xyPairs = ((lhs.x + lhs.y) * (rhs.x + rhs.y)) - (xx + yy) // 4, 5, 6, 7, 8
        val yzPairs = ((lhs.y + lhs.z) * (rhs.y + rhs.z)) - (yy + zz) // 9, 10, 11, 12, 13
        val xzPairs = ((lhs.x + lhs.z) * (rhs.x + rhs.z)) - (xx + zz) // 14, 15, 16, 17, 18

        val bzzPart = xzPairs - (b * zz) // 19, 20
        val bzz3Part = bzzPart.double() + bzzPart // 21, 22
        val yyMinusBzz3 = yy - bzz3Part // 23
        val yyPlusBzz3 = yy + bzz3Part // 24

        val zz3 = zz.double() + zz // 26, 27
        val bxzPart = (b * xzPairs) - (zz3 + xx) // 25, 28, 29
        val bxz3Part = bxzPart.double() + bxzPart // 30, 31
        val xx3MinusZz3 = xx.double() + xx - zz3 // 32, 33, 34

        val x3 = (yyPlusBzz3 * xyPairs) - (yzPairs * bxz3Part) // 35, 39, 40
        val y3 = (yyPlusBzz3 * yyMinusBzz3) + (xx3MinusZz3 * bxz3Part) // 36, 37, 38
        val z3 = (yyMinusBzz3 * yzPairs) + (xyPairs * xx3MinusZz3) // 41, 42, 43

        return ProjectivePoint(params, x3, y3, z3)
    }

    override fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> addMixed(
        lhs: ProjectivePoint<F, S>,
        rhs: AffinePoint<F, S>,
    ): ProjectivePoint<F, S> {
        val params = lhs.params
        val b = params.equationB

        val xx = lhs.x * rhs.x // 1
        val yy = lhs.y * rhs.y // 2
        val xyPairs = ((lhs.x + lhs.y) * (rhs.x + rhs.y)) - (xx + yy) // 3, 4, 5, 6, 7
        val yzPairs = (rhs.y * lhs.z) + lhs.y // 8, 9
        val xzPairs = (rhs.x * lhs.z) + lhs.x // 10, 11

        val bzPart = xzPairs - (b * lhs.z) // 12, 13
        val bz3Part = bzPart.double() + bzPart // 14, 15
        val yyMinusBzz3 = yy - bz3Part // 16
        val yyPlusBzz3 = yy + bz3Part // 17

        val z3 = lhs.z.double() + lhs.z // 19, 20
        val bxzPart = (b * xzPairs) - (z3 + xx) // 18, 21, 22
        val bxz3Part = bxzPart.double() + bxzPart // 23, 24
        val xx3MinusZz3 = xx.double() + xx - z3 // 25, 26, 27

        val x = (yyPlusBzz3 * xyPairs) - (yzPairs * bxz3Part) // 28, 32, 33
        val y = (yyPlusBzz3 * yyMinusBzz3) + (xx3MinusZz3 * bxz3Part) // 29, 30, 31
        val z = (yyMinusBzz3 * yzPairs) + (xyPairs * xx3MinusZz3) // 34, 35, 36

        val isId = rhs.isIdentity()
        return ProjectivePoint(
            params,
            params.selectField(x, lhs.x, isId),
            params.selectField(y, lhs.y, isId),
            params.selectField(z, lhs.z, isId),
        )
    }

    override fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> double(
        point: ProjectivePoint<F, S>,
    ): ProjectivePoint<F, S> {
        val params = point.params
        val b = params.equationB

        val xx = point.x.square() // 1
        val yy = point.y.square() // 2
        val zz = point.z.square() // 3
        val xy2 = (point.x * point.y).double() // 4, 5
        val xz2 = (point.x * point.z).double() // 6, 7

        val bzzPart = (b * zz) - xz2 // 8, 9
        val bzz3Part = bzzPart.double() + bzzPart // 10, 11
        val yyMinusBzz3 = yy - bzz3Part // 12
        val yyPlusBzz3 = yy + bzz3Part // 13
        val yFrag = yyPlusBzz3 * yyMinusBzz3 // 14
        val xFrag = yyMinusBzz3 * xy2 // 15

        val zz3 = zz.double() + zz // 16, 17
        val bxz2Part = (b * xz2) - (zz3 + xx) // 18, 19, 20
        val bxz6Part = bxz2Part.double() + bxz2Part // 21, 22
        val xx3MinusZz3 = xx.double() + xx - zz3 // 23, 24, 25

        val y = yFrag + (xx3MinusZz3 * bxz6Part) // 26, 27
        val yz2 = (point.y * point.z).double() // 28, 29
        val x = xFrag - (bxz6Part * yz2) // 30, 31
        val z = (yz2 * yy).double().double() // 32, 33, 34

        return ProjectivePoint(params, x, y, z)
    }
}

/**
 * Complete addition and exception-free doubling for curves with `a = 0`
 * (Renes-Costello-Batina 2015 Algorithms 7, 8, 9).
 */
public data object EquationAIsZero : PointArithmetic() {
    override fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> add(
        lhs: ProjectivePoint<F, S>,
        rhs: ProjectivePoint<F, S>,
    ): ProjectivePoint<F, S> {
        val params = lhs.params
        val b3 = params.equationB3

        var t0 = lhs.x * rhs.x // 1
        var t1 = lhs.y * rhs.y // 2
        var t2 = lhs.z * rhs.z // 3
        var t3 = lhs.x + lhs.y // 4
        var t4 = rhs.x + rhs.y // 5
        t3 *= t4 // 6
        t4 = t0 + t1 // 7
        t3 -= t4 // 8
        t4 = lhs.y + lhs.z // 9
        var x3 = rhs.y + rhs.z // 10
        t4 *= x3 // 11
        x3 = t1 + t2 // 12
        t4 -= x3 // 13
        x3 = lhs.x + lhs.z // 14
        var y3 = rhs.x + rhs.z // 15
        x3 *= y3 // 16
        y3 = t0 + t2 // 17
        y3 = x3 - y3 // 18
        x3 = t0.double() // 19
        t0 = x3 + t0 // 20
        t2 = b3 * t2 // 21
        var z3 = t1 + t2 // 22
        t1 -= t2 // 23
        y3 = b3 * y3 // 24
        x3 = t4 * y3 // 25
        t2 = t3 * t1 // 26
        x3 = t2 - x3 // 27
        y3 *= t0 // 28
        t1 *= z3 // 29
        y3 = t1 + y3 // 30
        t0 *= t3 // 31
        z3 *= t4 // 32
        z3 += t0 // 33

        return ProjectivePoint(params, x3, y3, z3)
    }

    override fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> addMixed(
        lhs: ProjectivePoint<F, S>,
        rhs: AffinePoint<F, S>,
    ): ProjectivePoint<F, S> {
        val params = lhs.params
        val b3 = params.equationB3

        var t0 = lhs.x * rhs.x // 1
        var t1 = lhs.y * rhs.y // 2
        var t3 = rhs.x + rhs.y // 3
        var t4 = lhs.x + lhs.y // 4
        t3 *= t4 // 5
        t4 = t0 + t1 // 6
        t3 -= t4 // 7
        t4 = rhs.y * lhs.z // 8
        t4 += lhs.y // 9
        var y3 = rhs.x * lhs.z // 10
        y3 += lhs.x // 11
        var x3 = t0.double() // 12
        t0 = x3 + t0 // 13
        val t2 = b3 * lhs.z // 14
        var z3 = t1 + t2 // 15
        t1 -= t2 // 16
        y3 = b3 * y3 // 17
        x3 = t4 * y3 // 18
        val t2a = t3 * t1 // 19
        x3 = t2a - x3 // 20
        y3 *= t0 // 21
        t1 *= z3 // 22
        y3 = t1 + y3 // 23
        t0 *= t3 // 24
        z3 *= t4 // 25
        z3 += t0 // 26

        val isId = rhs.isIdentity()
        return ProjectivePoint(
            params,
            params.selectField(x3, lhs.x, isId),
            params.selectField(y3, lhs.y, isId),
            params.selectField(z3, lhs.z, isId),
        )
    }

    override fun <F : PrimeFieldElement<F>, S : PrimeScalar<S>> double(
        point: ProjectivePoint<F, S>,
    ): ProjectivePoint<F, S> {
        val params = point.params
        val b3 = params.equationB3

        var t0 = point.y.square() // 1
        var z3 = t0.double() // 2
        z3 = z3.double() // 3
        z3 = z3.double() // 4
        var t1 = point.y * point.z // 5
        var t2 = point.z.square() // 6
        t2 = b3 * t2 // 7
        var x3 = t2 * z3 // 8
        var y3 = t0 + t2 // 9
        z3 = t1 * z3 // 10
        t1 = t2.double() // 11
        t2 = t1 + t2 // 12
        t0 -= t2 // 13
        y3 = t0 * y3 // 14
        y3 = x3 + y3 // 15
        t1 = point.x * point.y // 16
        x3 = t0 * t1 // 17
        x3 = x3.double() // 18

        return ProjectivePoint(params, x3, y3, z3)
    }
}
