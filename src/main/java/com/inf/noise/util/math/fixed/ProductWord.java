package com.inf.noise.util.math.fixed;

import java.util.Arrays;

/**
 * 定宽二补整数累加器：低位在前的 64 位分组，37 组共 2368 位。
 *
 * <p>
 * 精确链要在一次舍入之前把若干「权重尾数乘坐标」的乘积整段加完，Java 的原始类型装不下。容量由判据
 * {@code H + 3 - q <= 1252} 给出：轴项绝对值小于 {@code 2^(1252 + H + 3 - q)}，默认参数下是 {@code 2^2347}，
 * 所以三十七组够用。
 *
 * <p>
 * 循环只在最高有效组之下走。紧凑坐标下高位若干组恒为零，加乘的代价因此随坐标量级增长，不随容量增长。
 *
 * <p>
 * 越界即抛，不静默回绕：回绕会让一次舍入得到另一个值，而症状出现在很远的地形上。调用方应当已经用判据排除了
 * 这类配置，这里的检查是兜底而不是判据。
 *
 * <p>
 * 一个实例就是一份工作区，不可跨线程共享。{@link #magnitude()} 返回内部数组，只在本次读取有效。
 */
public final class ProductWord {

    /** 三十七组，2368 位。 */
    public static final int LIMBS = 37;

    /** 一个乘积的精确幅值与符号。幅值数组交出之后不再被写。 */
    public record Product(long[] magnitude, int top, boolean negative) {
    }

    private final long[] value = new long[LIMBS];

    private final long[] staging = new long[LIMBS + 1];

    private final long[] magnitude = new long[LIMBS];

    private int magnitudeTop;

    /** 归零。 */
    public void clear() {
        Arrays.fill(this.value, 0L);
    }

    public boolean isZero() {
        for (long limb : this.value) {
            if (limb != 0L) {
                return false;
            }
        }
        return true;
    }

    /** 二补表示的最高位，即结果是否为负。 */
    public boolean isNegative() {
        return this.value[LIMBS - 1] < 0L;
    }

    /** 幅值，低位在前。返回内部数组，只在本次读取有效，调用方不得留存。
     *
     * <p>顺带刷新 {@link #magnitudeTop()}。
     */
    public long[] magnitude() {
        if (this.isNegative()) {
            long carry = 1L;
            for (int index = 0; index < LIMBS; index++) {
                long flipped = ~this.value[index];
                long sum = flipped + carry;
                carry = carry == 0L ? 0L : (sum == 0L ? 1L : 0L);
                this.magnitude[index] = sum;
            }
        } else {
            System.arraycopy(this.value, 0, this.magnitude, 0, LIMBS);
        }
        this.magnitudeTop = 0;
        for (int index = LIMBS - 1; index >= 0; index--) {
            if (this.magnitude[index] != 0L) {
                this.magnitudeTop = index + 1;
                break;
            }
        }
        return this.magnitude;
    }

    /** 最近一次 {@link #magnitude()} 的组数。 */
    public int magnitudeTop() {
        return this.magnitudeTop;
    }

    /** 单组常数一，给「只加权不乘」的入口当乘数。 */
    private static final long[] UNIT = { 1L };

    /** 加上正负号已定的精确乘积。 */
    public void addProduct(Product product, boolean flip) {
        this.accumulate(product.magnitude(), product.top(), UNIT, 1, product.negative() != flip, 0);
    }

    /** 无符号乘积的幅值与符号。幅值长度比 {@link #LIMBS} 多两组，留给最高位的进位。 */
    public static Product multiply(long[] a, int aTop, long[] b, int bTop, boolean negative) {
        long[] out = new long[LIMBS + 2];
        int top = multiplyInto(out, a, aTop, b, bTop);
        return new Product(out, top, negative);
    }

    /** 返回 {@code source << shift}，长度比 {@link #LIMBS} 多两组。 */
    public static long[] shifted(long[] source, int top, int shift) {
        long[] out = new long[LIMBS + 2];
        System.arraycopy(source, 0, out, 0, Math.min(top, source.length));
        if (shift > 0) {
            shiftLeft(out, shift);
        }
        return out;
    }

    /** 非零组数，全零为零。 */
    public static int topOf(long[] source) {
        for (int index = source.length - 1; index >= 0; index--) {
            if (source[index] != 0L) {
                return index + 1;
            }
        }
        return 0;
    }

    /** 加上 {@code ± (source * scalar) << shift}，{@code scalar} 是单组整数。 */
    public void addScaled(long[] source, int sourceTop, long scalar, boolean negative, int shift) {
        long[] one = { Math.abs(scalar) };
        this.accumulate(source, sourceTop, one, 1, negative != (scalar < 0L), shift);
    }

    /**
     * 加上 {@code ± (a * b) << shift}。三个入口最终都到这里。
     *
     * <p>
     * 乘积先按无符号算成幅值，再按需整体取补并左移，最后一次加进累加器。左移在累加器里做，不在 {@code long} 里
     * 做：{@code shift} 到六十时 {@code long} 早已溢出。
     */
    private void accumulate(long[] a, int aTop, long[] b, int bTop, boolean negative, int shift) {
        Arrays.fill(this.staging, 0L);
        int productTop = multiplyInto(this.staging, a, aTop, b, bTop);
        int bits = bitLengthOf(this.staging, productTop);
        if (bits + shift > LIMBS * 64 - 1) {
            throw new IllegalStateException("farlands: fixed product exceeds " + (LIMBS * 64) + " bits, "
                    + bits + " bits shifted by " + shift);
        }
        if (shift > 0) {
            shiftLeft(this.staging, shift);
        }
        if (negative) {
            negate(this.staging);
        }
        addInto(this.value, this.staging);
    }

    /** 无符号乘，写进 {@code target}，返回结果的组数。 */
    private static int multiplyInto(long[] target, long[] a, int aTop, long[] b, int bTop) {
        int top = 0;
        for (int i = 0; i < aTop; i++) {
            long left = a[i];
            if (left == 0L) {
                continue;
            }
            long carry = 0L;
            for (int j = 0; j < bTop; j++) {
                int slot = i + j;
                long low = left * b[j];
                long high = Math.unsignedMultiplyHigh(left, b[j]);
                long sum = target[slot] + low;
                long carryLow = Long.compareUnsigned(sum, low) < 0 ? 1L : 0L;
                long upper = target[slot + 1] + high;
                long carryHigh = Long.compareUnsigned(upper, high) < 0 ? 1L : 0L;
                long upperSum = upper + carryLow;
                long carryUpper = Long.compareUnsigned(upperSum, carryLow) < 0 ? 1L : 0L;
                target[slot] = sum;
                target[slot + 1] = upperSum;
                carry = carryHigh + carryUpper;
                int probe = slot + 2;
                while (carry != 0L) {
                    if (probe >= target.length) {
                        throw new IllegalStateException("farlands: fixed product exceed " + target.length + " limbs");
                    }
                    long next = target[probe] + carry;
                    carry = Long.compareUnsigned(next, carry) < 0 ? 1L : 0L;
                    target[probe] = next;
                    probe++;
                }
            }
            int reach = i + bTop;
            if (reach > top) {
                top = reach;
            }
        }
        while (top > 0 && target[top - 1] == 0L) {
            top--;
        }
        return top;
    }

    private static int bitLengthOf(long[] source, int top) {
        if (top == 0) {
            return 0;
        }
        return (top - 1) * 64 + (64 - Long.numberOfLeadingZeros(source[top - 1]));
    }

    private static void shiftLeft(long[] target, int shift) {
        int limbs = shift >>> 6;
        int bits = shift & 63;
        if (limbs > 0) {
            for (int index = target.length - 1; index >= limbs; index--) {
                target[index] = target[index - limbs];
            }
            for (int index = 0; index < limbs; index++) {
                target[index] = 0L;
            }
        }
        if (bits > 0) {
            for (int index = target.length - 1; index >= 1; index--) {
                target[index] = target[index] << bits | target[index - 1] >>> (64 - bits);
            }
            target[0] <<= bits;
        }
    }

    private static void negate(long[] target) {
        long carry = 1L;
        for (int index = 0; index < target.length; index++) {
            long flipped = ~target[index];
            long sum = flipped + carry;
            carry = carry == 0L ? 0L : (sum == 0L ? 1L : 0L);
            target[index] = sum;
        }
    }

    private static void addInto(long[] target, long[] addend) {
        long carry = 0L;
        for (int index = 0; index < target.length; index++) {
            long sum = target[index] + addend[index];
            long carryLow = Long.compareUnsigned(sum, addend[index]) < 0 ? 1L : 0L;
            long upper = sum + carry;
            long carryUpper = Long.compareUnsigned(upper, carry) < 0 ? 1L : 0L;
            target[index] = upper;
            carry = carryLow + carryUpper;
        }
        if (carry != 0L) {
            throw new IllegalStateException("farlands: fixed product exceeds " + (LIMBS * 64) + " bits");
        }
    }
}
