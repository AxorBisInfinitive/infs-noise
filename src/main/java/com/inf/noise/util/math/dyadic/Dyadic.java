package com.inf.noise.util.math.dyadic;

import java.math.BigInteger;

import love.crysh.long2.ints.Int1024;

/**
 * dyadic 有理数：{@code value = numerator * 2^exponent}。
 *
 * <p>
 * 分子在构造时去掉尾部零，所以同一个值有唯一表示，指数可以直接比较。这一层存在的理由是多形式系数与锚点值要**精确**
 * 累加：多项式系数全部由 double 的原始位模式与 2 的幂乘出来，落在 dyadic 上，没有舍入。
 *
 * <p>
 * 不可变，无并发状态。
 */
public final class Dyadic implements Comparable<Dyadic> {

    public static final Dyadic ZERO = new Dyadic(BigInteger.ZERO, 0);

    public static final Dyadic ONE = new Dyadic(BigInteger.ONE, 0);

    private final BigInteger numerator;

    private final int exponent;

    private Dyadic(BigInteger numerator, int exponent) {
        if (numerator.signum() == 0) {
            this.numerator = BigInteger.ZERO;
            this.exponent = 0;
            return;
        }
        int trailing = numerator.getLowestSetBit();
        if (trailing > 0) {
            this.numerator = numerator.shiftRight(trailing);
            this.exponent = exponent + trailing;
        } else {
            this.numerator = numerator;
            this.exponent = exponent;
        }
    }

    public static Dyadic of(BigInteger numerator, int exponent) {
        return new Dyadic(numerator, exponent);
    }

    public static Dyadic of(long value) {
        return new Dyadic(BigInteger.valueOf(value), 0);
    }

    /** 精确接收 1024 位整数；{@code toBytes} 是大端补码。 */
    public static Dyadic of(Int1024 value) {
        return new Dyadic(new BigInteger(value.toBytes()), 0);
    }

    public static Dyadic powerOfTwo(int exponent) {
        return new Dyadic(BigInteger.ONE, exponent);
    }

    public BigInteger numerator() {
        return this.numerator;
    }

    public int exponent() {
        return this.exponent;
    }

    public int signum() {
        return this.numerator.signum();
    }

    public boolean isZero() {
        return this.numerator.signum() == 0;
    }

    /** 二进制位长，负值取绝对值的位长。 */
    public int bitLength() {
        return this.numerator.abs().bitLength();
    }

    public Dyadic negate() {
        return new Dyadic(this.numerator.negate(), this.exponent);
    }

    public Dyadic abs() {
        return this.numerator.signum() < 0 ? negate() : this;
    }

    public Dyadic add(Dyadic other) {
        if (other.isZero()) {
            return this;
        }
        if (this.isZero()) {
            return other;
        }
        int shared = Math.min(this.exponent, other.exponent);
        return new Dyadic(this.numerator.shiftLeft(this.exponent - shared)
                .add(other.numerator.shiftLeft(other.exponent - shared)), shared);
    }

    public Dyadic subtract(Dyadic other) {
        return add(other.negate());
    }

    public Dyadic multiply(Dyadic other) {
        return new Dyadic(this.numerator.multiply(other.numerator), this.exponent + other.exponent);
    }

    public Dyadic multiply(long factor) {
        return factor == 0L ? ZERO
                : new Dyadic(this.numerator.multiply(BigInteger.valueOf(factor)), this.exponent);
    }

    @Override
    public int compareTo(Dyadic other) {
        if (this.exponent == other.exponent) {
            return this.numerator.compareTo(other.numerator);
        }
        int shared = Math.min(this.exponent, other.exponent);
        return this.numerator.shiftLeft(this.exponent - shared)
                .compareTo(other.numerator.shiftLeft(other.exponent - shared));
    }

    @Override
    public boolean equals(Object other) {
        return other instanceof Dyadic dyadic && this.exponent == dyadic.exponent
                && this.numerator.equals(dyadic.numerator);
    }

    @Override
    public int hashCode() {
        return 31 * this.numerator.hashCode() + this.exponent;
    }

    @Override
    public String toString() {
        return this.numerator + "*2^" + this.exponent;
    }
}
