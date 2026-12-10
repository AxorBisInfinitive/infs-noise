package com.inf.noise.util.math.dyadic;

import java.math.BigInteger;

import love.crysh.long2.binaries.binary1280.Binary1280;

/**
 * 53 位尾数加独立整数指数的向外区间。
 *
 * <p>
 * 存在的理由：多项式与锚点值的量级可以到 {@code 2^22000}、也可以小到 {@code 2^-20000}，double 的指数域装不下，但
 * 判据只需要 53 位有效数字。所以端点写成「尾数在 {@code ±[1, 2)}、指数单独记」，加乘都在这一对上演算。
 *
 * <p>
 * <b>向外是硬要求。</b>每次运算之后按操作数量级补一个相对松弛 {@code 2^-40}，盖住两次加法对齐时被丢掉的那一项与
 * 逐次乘加的舍入。宁可宽：宽了只是少判几格，窄了会判错。
 *
 * <p>
 * 不可变。
 */
public final class Interval53 {

    /** 每次运算后的相对外扩。盖住对齐丢项与乘加舍入，比实际误差大几个数量级。 */
    private static final int SLACK = -40;

    /** 对齐差超过这个位数时，小项只影响尾数舍入方向，直接判它可忽略。 */
    private static final int IGNORABLE = 64;

    /** 材料判据的门槛 {@code 2^-1075}。 */
    private static final End THRESHOLD = new End(1.0, -1075);

    private Interval53() {
    }

    /** 区间端点：{@code value = mantissa * 2^exponent}，{@code mantissa} 为 0 或落在 {@code ±[1, 2)}。 */
    public record End(double mantissa, int exponent) implements Comparable<End> {

        public static final End ZERO = new End(0.0, 0);

        public double mantissa() {
            return this.mantissa;
        }

        public int exponent() {
            return this.exponent;
        }

        public int signum() {
            return this.mantissa == 0.0 ? 0 : this.mantissa > 0.0 ? 1 : -1;
        }

        public End negate() {
            return new End(-this.mantissa, this.exponent);
        }

        public boolean isZero() {
            return this.mantissa == 0.0;
        }

        @Override
        public int compareTo(End other) {
            if (this.mantissa == 0.0) {
                return other.mantissa == 0.0 ? 0 : -other.signum();
            }
            if (other.mantissa == 0.0) {
                return signum();
            }
            int sign = signum();
            if (sign != other.signum()) {
                return sign > 0 ? 1 : -1;
            }
            if (this.exponent != other.exponent) {
                boolean largerExponent = this.exponent > other.exponent;
                return sign > 0 == largerExponent ? 1 : -1;
            }
            return Double.compare(this.mantissa, other.mantissa);
        }
    }

    /** 一个有界区间，两端均已向外舍入。 */
    public record Interval(End low, End high) {

        public End low() {
            return this.low;
        }

        public End high() {
            return this.high;
        }

        public Interval negate() {
            return new Interval(this.high.negate(), this.low.negate());
        }

        public Interval add(Interval other) {
            return Interval53.widen(new Interval(Interval53.add(this.low, other.low),
                    Interval53.add(this.high, other.high)));
        }

        public Interval subtract(Interval other) {
            return add(other.negate());
        }

        public Interval multiply(Interval other) {
            End p0 = Interval53.multiply(this.low, other.low);
            End p1 = Interval53.multiply(this.low, other.high);
            End p2 = Interval53.multiply(this.high, other.low);
            End p3 = Interval53.multiply(this.high, other.high);
            return Interval53.widen(new Interval(Interval53.min(Interval53.min(p0, p1), Interval53.min(p2, p3)),
                    Interval53.max(Interval53.max(p0, p1), Interval53.max(p2, p3))));
        }

        /** 乘一个已知符号的常数。正数不动端点，负数翻转。 */
        public Interval multiplyBy(End factor) {
            if (factor.signum() >= 0) {
                return new Interval(Interval53.multiply(this.low, factor),
                        Interval53.multiply(this.high, factor)).widen();
            }
            return new Interval(Interval53.multiply(this.high, factor),
                    Interval53.multiply(this.low, factor)).widen();
        }

        /** 乘 2 的整数次幂，精确。 */
        public Interval scale(int powerOfTwo) {
            return new Interval(new End(this.low.mantissa(), this.low.exponent() + powerOfTwo),
                    new End(this.high.mantissa(), this.high.exponent() + powerOfTwo));
        }

        public Interval hull(Interval other) {
            return new Interval(Interval53.min(this.low, other.low), Interval53.max(this.high, other.high));
        }

        public boolean isOrdered() {
            return this.low.compareTo(this.high) <= 0;
        }

        /** 是否整段落在门槛之上，即每个体素的 {@code toDouble() > 0}。 */
        public boolean whollyPositive() {
            return this.low.compareTo(THRESHOLD) > 0;
        }

        /** 是否整段落在门槛之下或等于门槛。 */
        public boolean whollyAtOrBelow() {
            return this.high.compareTo(THRESHOLD) <= 0;
        }

        public Interval widen() {
            return Interval53.widen(this);
        }

        /**
         * 整格判定也覆盖精确采样器的插值舍入。采用比 Binary1280 的 2^-1240 余量更宽的
         * 53 位相对松弛，门槛下限同时盖住 Binary1280 的次正规舍入。
         */
        public Interval widenForInterpolation() {
            End magnitude = Interval53.max(THRESHOLD, Interval53.max(abs(this.low), abs(this.high)));
            End slack = new End(magnitude.mantissa(), magnitude.exponent() + SLACK);
            return this.add(new Interval(slack.negate(), slack));
        }
    }

    /** 一个点的区间，两端各自向外舍入一次。 */
    public static Interval point(Dyadic value) {
        return new Interval(of(value, false), of(value, true));
    }

    /** 1280 位常量的外包：两端各按方向舍入到 53 位。 */
    public static Interval spanOf(Binary1280 value) {
        return point(dyadicOf(value));
    }

    /** 1280 位值作为点区间：与 {@link #spanOf} 同义，供「算出的一路和」直接转成区间。 */
    public static Interval point(Binary1280 value) {
        return point(dyadicOf(value));
    }

    public static Interval point(long value) {
        return point(Dyadic.of(value));
    }

    /** 由一个或多个 dyadic 的上下界构造。 */
    public static Interval between(Dyadic low, Dyadic high) {
        return new Interval(of(low, false), of(high, true));
    }

    /** 两个 1280 位端点直接构成区间，两端各按方向舍入。 */
    public static Interval between(Binary1280 low, Binary1280 high) {
        return new Interval(of(dyadicOf(low), false), of(dyadicOf(high), true));
    }

    public static End of(long value) {
        return of(Dyadic.of(value), false);
    }

    public static End of(Binary1280 value) {
        return of(dyadicOf(value), false);
    }

    /** 精确加宽到 53 位尾数，{@code up} 表示朝正无穷取整。 */
    public static End of(Dyadic value, boolean up) {
        int sign = value.signum();
        if (sign == 0) {
            return End.ZERO;
        }
        BigInteger magnitude = value.numerator().abs();
        int bits = magnitude.bitLength();
        int shift = bits - 53;
        BigInteger top = shift > 0 ? magnitude.shiftRight(shift) : magnitude.shiftLeft(-shift);
        boolean sticky = shift > 0 && magnitude.getLowestSetBit() < shift;
        if ((sign > 0) == up && sticky) {
            top = top.add(BigInteger.ONE);
        }
        int exponent = value.exponent() + shift;
        if (top.bitLength() > 53) {
            top = top.shiftRight(1);
            exponent++;
        }
        double mantissa = top.doubleValue() * 0x1.0p-52;
        return new End(sign > 0 ? mantissa : -mantissa, exponent + 52);
    }

    public static Interval widen(Interval interval) {
        End magnitude = max(abs(interval.low()), abs(interval.high()));
        if (magnitude.isZero()) {
            return interval;
        }
        End slack = new End(magnitude.mantissa(), magnitude.exponent() + SLACK);
        return new Interval(add(interval.low(), slack.negate()), add(interval.high(), slack));
    }

    /** 两个端点的和，对齐后按 double 相加，误差由调用方的外扩覆盖。 */
    public static End add(End a, End b) {        if (a.isZero()) {
            return b;
        }
        if (b.isZero()) {
            return a;
        }
        int difference = a.exponent() - b.exponent();
        if (difference > IGNORABLE) {
            return a;
        }
        if (difference < -IGNORABLE) {
            return b;
        }
        int exponent = Math.min(a.exponent(), b.exponent());
        return normalize(Math.scalb(a.mantissa(), a.exponent() - exponent)
                + Math.scalb(b.mantissa(), b.exponent() - exponent), exponent);
    }

    /** 两个端点的积。 */
    public static End multiply(End a, End b) {
        if (a.isZero() || b.isZero()) {
            return End.ZERO;
        }
        return normalize(a.mantissa() * b.mantissa(), a.exponent() + b.exponent());
    }

    private static End normalize(double mantissa, int exponent) {
        if (mantissa == 0.0) {
            return End.ZERO;
        }
        while (Math.abs(mantissa) >= 2.0) {
            mantissa *= 0.5;
            exponent++;
        }
        while (Math.abs(mantissa) < 1.0) {
            mantissa *= 2.0;
            exponent--;
        }
        return new End(mantissa, exponent);
    }

    private static End min(End a, End b) {
        return a.compareTo(b) <= 0 ? a : b;
    }

    private static End max(End a, End b) {
        return a.compareTo(b) >= 0 ? a : b;
    }

    /** 端点取绝对值，指数不变，尾数取反即可。 */
    private static End abs(End value) {
        return value.mantissa() < 0.0 ? value.negate() : value;
    }

    /**
     * Binary1280 转 dyadic。
     *
     * <p>
     * {@code toBytes()} 给的是 160 字节的**浮点编码**，不是补码整数：1 位符号、28 位偏置指数、1251 位小数。直接交给
     * {@code new BigInteger(bytes)} 会把 {@code 1.0} 读成约 {@code 1.9999999851 * 2^1277}、把 {@code -0.0} 读成
     * {@code -2^1279}，而这条转换进入 selector 的钳制门槛、归一化常量与整条密度链。
     *
     * <p>
     * 位段从 {@link Binary1280#FORMAT} 取，不写死数字：precision 含隐含位，所以小数是 {@code precision - 1} 位；指数
     * 域全零表示次正规数，此时没有隐含位。指数按 {@code max(field, 1) - bias - 小数位数} 折算，与
     * {@code maxExponent} 的定义一处。
     *
     * <p>
     * 非有限值没有对应的 dyadic，直接抛；调用方在快路径入口先拒，走不到这里。
     */
    private static Dyadic dyadicOf(Binary1280 value) {
        if (!value.isFinite()) {
            throw new ArithmeticException("farlands: non-finite Binary1280 cannot enter a dyadic interval");
        }
        byte[] bytes = value.toBytes();
        int width = bytes.length * 8;
        int fractionBits = Binary1280.FORMAT.precision() - 1;
        int fieldBits = width - 1 - fractionBits;
        int bias = Binary1280.FORMAT.maxExponent();
        BigInteger raw = new BigInteger(1, bytes);
        boolean negative = raw.testBit(width - 1);
        long field = raw.shiftRight(fractionBits).longValue() & ((1L << fieldBits) - 1L);
        BigInteger fraction = raw.and(BigInteger.ONE.shiftLeft(fractionBits).subtract(BigInteger.ONE));
        BigInteger mantissa = field == 0L ? fraction : fraction.setBit(fractionBits);
        int exponent = (int) (Math.max(field, 1L) - (long) bias - (long) fractionBits);
        return Dyadic.of(negative ? mantissa.negate() : mantissa, exponent);
    }
}
