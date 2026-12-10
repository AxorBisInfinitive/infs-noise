package com.inf.noise.util.math.fixed;

import java.util.Arrays;
import love.crysh.long2.binaries.binary1280.Binary1280;
import love.crysh.long2.binaries.binary1280.Binary1280Dyadic;

/** 1252 位权重与至多 1252 位坐标和的定宽乘积，低组在前。 */
public final class SignedWords {

    private static final int LIMBS = 40;
    public static final int CAPACITY_BITS = LIMBS * Long.SIZE;
    private static final long[] EMPTY = new long[0];
    public static final Value ZERO = new Value(EMPTY, false);

    public record Value(long[] words, boolean negative) {
        public int bits() {
            return bitLength(this.words, this.words.length);
        }
    }

    public record Dyadic(Value value, long exponent) {
        public static Dyadic of(Binary1280 value) {
            if (value.isZero()) {
                return new Dyadic(ZERO, 0L);
            }
            long[] raw = Binary1280Dyadic.magnitude(value);
            int low = 0;
            while (raw[low] == 0L) {
                low++;
            }
            int zeros = Long.numberOfTrailingZeros(raw[low]);
            long[] mantissa = new long[raw.length - low];
            for (int i = 0; i < mantissa.length; i++) {
                int source = i + low;
                mantissa[i] = raw[source] >>> zeros;
                if (zeros != 0 && source + 1 < raw.length) {
                    mantissa[i] |= raw[source + 1] << (Long.SIZE - zeros);
                }
            }
            return new Dyadic(new Value(trim(mantissa), value.signBit()),
                    value.scaleExponent() + (long) low * Long.SIZE + zeros);
        }

        /** 低位已归一化，公共网格必须能整除该坐标。 */
        public Value onGrid(long grid) {
            if (this.value.words.length == 0) {
                return ZERO;
            }
            if (this.exponent < grid) {
                throw new IllegalArgumentException("coordinate is off the product grid");
            }
            return shift(this.value, Math.toIntExact(this.exponent - grid));
        }
    }

    private final long[] words = new long[LIMBS];
    private int size;
    private boolean negative;

    public void clear() {
        Arrays.fill(this.words, 0, this.size, 0L);
        this.size = 0;
        this.negative = false;
    }

    public void add(Value term, boolean subtract) {
        long[] other = term.words;
        if (other.length == 0) {
            return;
        }
        boolean otherNegative = term.negative ^ subtract;
        if (this.size == 0) {
            System.arraycopy(other, 0, this.words, 0, other.length);
            this.size = other.length;
            this.negative = otherNegative;
            return;
        }
        if (this.negative == otherNegative) {
            this.addMagnitude(other);
            return;
        }
        int comparison = this.compareMagnitude(other);
        if (comparison == 0) {
            this.clear();
            return;
        }
        boolean reverse = comparison < 0;
        int length = reverse ? other.length : this.size;
        long borrow = 0L;
        for (int i = 0; i < length; i++) {
            long a = this.words[i];
            long b = i < other.length ? other[i] : 0L;
            long larger = reverse ? b : a;
            long smaller = reverse ? a : b;
            long difference = larger - smaller - borrow;
            int order = Long.compareUnsigned(larger, smaller);
            borrow = order < 0 || order == 0 && borrow != 0L ? 1L : 0L;
            this.words[i] = difference;
        }
        this.size = used(this.words, length);
        this.negative = reverse ? otherNegative : this.negative;
    }

    private int compareMagnitude(long[] other) {
        if (this.size != other.length) {
            return Integer.compare(this.size, other.length);
        }
        for (int i = this.size - 1; i >= 0; i--) {
            int comparison = Long.compareUnsigned(this.words[i], other[i]);
            if (comparison != 0) {
                return comparison;
            }
        }
        return 0;
    }

    private void addMagnitude(long[] other) {
        long carry = 0L;
        int length = Math.max(this.size, other.length);
        for (int i = 0; i < length; i++) {
            long a = this.words[i];
            long b = i < other.length ? other[i] : 0L;
            long partial = a + b;
            long sum = partial + carry;
            carry = Long.compareUnsigned(partial, a) < 0 || Long.compareUnsigned(sum, partial) < 0 ? 1L : 0L;
            this.words[i] = sum;
        }
        this.size = length;
        if (carry != 0L) {
            this.words[this.size++] = carry;
        }
    }

    public Value copy() {
        return new Value(Arrays.copyOf(this.words, this.size), this.negative);
    }

    public Binary1280 round(boolean weightNegative, long exponent) {
        if (this.size == 0) {
            return weightNegative ? Binary1280.ZERO.negate() : Binary1280.ZERO;
        }
        return Binary1280Dyadic.roundDyadic(this.negative ^ weightNegative, this.words, exponent);
    }

    public static Value shift(Value value, int bits) {
        if (value.words.length == 0 || bits == 0) {
            return value;
        }
        int groups = bits / Long.SIZE;
        int remainder = bits % Long.SIZE;
        long[] result = new long[value.words.length + groups + (remainder == 0 ? 0 : 1)];
        for (int i = 0; i < value.words.length; i++) {
            int target = i + groups;
            result[target] |= value.words[i] << remainder;
            if (remainder != 0) {
                result[target + 1] = value.words[i] >>> (Long.SIZE - remainder);
            }
        }
        return new Value(trim(result), value.negative);
    }

    public static Value multiply(Value first, Value second) {
        long[] a = first.words;
        long[] b = second.words;
        if (a.length == 0 || b.length == 0) {
            return ZERO;
        }
        long[] result = new long[a.length + b.length];
        for (int i = 0; i < a.length; i++) {
            long carry = 0L;
            for (int j = 0; j < b.length; j++) {
                int slot = i + j;
                long low = a[i] * b[j];
                long high = Math.unsignedMultiplyHigh(a[i], b[j]);
                long partial = low + result[slot];
                long sum = partial + carry;
                // 一个 limb 的乘积加两个 limb 的值仍可由无符号 128 位承载。
                high += Long.compareUnsigned(partial, low) < 0 ? 1L : 0L;
                high += Long.compareUnsigned(sum, partial) < 0 ? 1L : 0L;
                result[slot] = sum;
                carry = high;
            }
            result[i + b.length] = carry;
        }
        return new Value(trim(result), first.negative ^ second.negative);
    }

    private static long[] trim(long[] words) {
        int length = used(words, words.length);
        return length == words.length ? words : Arrays.copyOf(words, length);
    }

    private static int used(long[] words, int length) {
        while (length > 0 && words[length - 1] == 0L) {
            length--;
        }
        return length;
    }

    private static int bitLength(long[] words, int length) {
        return length == 0 ? 0 : length * Long.SIZE - Long.numberOfLeadingZeros(words[length - 1]);
    }
}
