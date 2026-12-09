package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;
import love.crysh.long2.binaries.binary1280.Binary1280;
import love.crysh.long2.ints.Int1024;

/**
 * 一路噪声按阶需要的输入：每阶的缩放后坐标，以及每阶的区间半径 {@code Q[k]}。
 *
 * <p>
 * 两者都只由参数与坐标决定，与种子无关。所以 low 与 high 在频率、阶数、折叠、persistence、lacunarity 全同时可以共享
 * 同一份，省掉第二遍坐标与界的构造。
 *
 * <p>
 * 区间半径 {@code Q} 只算整数指数，不跑 smoothstep、不做哈希：
 *
 * <pre>
 * b[i] = cb[i] + fb[i] + k                     |坐标| &lt; 2^cb，|频率| &lt;= 2^fb，|2^k| = 2^k
 * D[i] = 该轴在 int32 内 ? 1 : 2^(max(b,31)+1)
 * W[i] = 该轴在 int32 内 ? 4 : 16 D[i]^3
 * G    = 4 max(D)
 * Q[k] = G * product(2 W[i]) * 2^(1-k)
 * </pre>
 *
 * <p>
 * 界外的指数由三个因子的指数上界相加得到，不把缩放后的值转回 {@code Int1024}：那个类型到 {@code 2^1023} 就饱和，
 * 位长封顶 1024，而 {@code |F|} 可以到 {@code 2^2076}。一旦把指数压平，{@code D} 按三次方缩、{@code Q} 掉几个量级，
 * 证书就变成假的，而症状是一整段被判成实心。
 *
 * <p>
 * {@code cb} 取的是坐标 {@code Int1024} 的位长，那是精确的：坐标本来就是这个类型，不存在收窄。{@code fb} 取的是频率
 * 的 {@code ceil(log2|f|)}，随噪声固定，在 {@link ExPrecisionCwgNoise} 构造时算一次。
 */
final class ExPrecisionFlowProfile {

    private static final Binary1280 ZERO = Binary1280.ZERO;

    private static final Binary1280 ONE = Binary1280.ONE;

    /** int32 的两端，判「在 int32 内」用严格不等号。 */
    private static final Binary1280 INT32_MIN = Binary1280.of((double) Integer.MIN_VALUE);

    private static final Binary1280 INT32_MAX = Binary1280.of((double) Integer.MAX_VALUE);

    /** 每阶的缩放后坐标，三轴。 */
    final Binary1280[][] coordinates;

    /** 每阶的区间半径。 */
    final Binary1280[] bounds;

    private final int octaves;

    ExPrecisionFlowProfile(ExPrecisionCwgNoise owner, Int1024 x, Int1024 y, Int1024 z) {
        this(owner, x, y, z, Integer.MAX_VALUE);
    }

    /**
     * 只铺前 {@code stop} 阶。
     *
     * <p>
     * 冻结后缀改由多项式算时，前缀只有 {@code [0, stop)}，所以坐标与界的数组也只该铺这么长：冻结起点通常只有二到八阶，
     * 铺满十六阶等于把省下来的成本又付一遍。
     */
    ExPrecisionFlowProfile(ExPrecisionCwgNoise owner, Int1024 x, Int1024 y, Int1024 z, int stop) {
        ExPrecisionFlowNoise.Parameters parameters = owner.flow().parameters();
        ExPrecisionCwgNoise.AxisBits frequencyBits = owner.frequencyBits();
        this.octaves = Math.min(stop, parameters.octaves());
        boolean withoutVertical = parameters.frequencyY().isZero();
        this.coordinates = new Binary1280[this.octaves][3];
        this.bounds = new Binary1280[this.octaves];
        int coordinateBitsX = farlands$coordinateBits(x);
        int coordinateBitsY = farlands$coordinateBits(y);
        int coordinateBitsZ = farlands$coordinateBits(z);
        Binary1280 scaledX = Binary1280.of(x).multiply(parameters.frequencyX());
        Binary1280 scaledY = withoutVertical ? ZERO : Binary1280.of(y).multiply(parameters.frequencyY());
        Binary1280 scaledZ = Binary1280.of(z).multiply(parameters.frequencyZ());
        for (int k = 0; k < this.octaves; k++) {
            this.coordinates[k][0] = scaledX;
            this.coordinates[k][1] = scaledY;
            this.coordinates[k][2] = scaledZ;
            // |x·f·2^k| < 2^(cb + fb + k)，三个因子各取自己的指数上界相加，不把缩放后的值转回窄类型。
            this.bounds[k] = farlands$bound(scaledX, scaledY, scaledZ,
                    coordinateBitsX + frequencyBits.x() + k,
                    coordinateBitsY + frequencyBits.y() + k,
                    coordinateBitsZ + frequencyBits.z() + k, k, withoutVertical);
            scaledX = scaledX.multiply(parameters.lacunarity());
            scaledY = scaledY.multiply(parameters.lacunarity());
            scaledZ = scaledZ.multiply(parameters.lacunarity());
        }
    }

    int octaves() {
        return this.octaves;
    }

    /**
     * 该轴坐标的位长上界：{@code |x| < 2^bits}。
     *
     * <p>
     * {@code abs} 在 {@code Int1024.MIN_VALUE} 上回绕，回绕后仍是负数，所以先看符号再取位长。位长取自非负值，补码
     * 语义那一格偏差在这里不会出现。
     */
    private static int farlands$coordinateBits(Int1024 value) {
        Int1024 magnitude = Int1024.abs(value);
        if (magnitude.isNegative()) {
            return 1024;
        }
        int bits = magnitude.bitLength();
        return bits > 1024 ? 1024 : bits;
    }

    /** 一阶的区间半径。 */
    private static Binary1280 farlands$bound(Binary1280 scaledX, Binary1280 scaledY, Binary1280 scaledZ,
            int bitsX, int bitsY, int bitsZ, int octave, boolean withoutVertical) {
        int logDx = farlands$log2D(scaledX, bitsX);
        int logDy = withoutVertical ? 0 : farlands$log2D(scaledY, bitsY);
        int logDz = farlands$log2D(scaledZ, bitsZ);
        int exponent = farlands$axisTerm(logDx) + farlands$axisTerm(logDy) + farlands$axisTerm(logDz);
        int maxLogD = Math.max(Math.max(logDx, logDy), logDz);
        // G = 4 max(D) 贡献 2 + maxLogD，最后那一项 2^(1-k) 同时盖住 persistence 与 doubledOffset 的余量。
        return Binary1280.scalb(ONE, (long) exponent + (long) maxLogD + 3L - (long) octave);
    }

    /** 该轴的 {@code log2(2W)}：int32 内 {@code 2W = 8}，否则 {@code 2W = 32 D^3}。 */
    private static int farlands$axisTerm(int logD) {
        return logD == 0 ? 3 : 5 + 3 * logD;
    }

    /**
     * 该轴的 {@code log2(D)}，int32 内为 0 表示 {@code D = 1}。
     *
     * <p>
     * 界外的分支用调用方给的因子指数上界 {@code bits}：{@code |F| < 2^bits}，而 {@code |i| <= 2^31}，所以
     * {@code |F - i| < 2^bits + 2^31 <= 2^(max(bits,31)+1)}。
     *
     * <p>
     * 此处不得把 {@code F} 转回 {@code Int1024} 再取位长：那个类型到 {@code 2^1023} 就饱和，位长封顶 1024，而
     * {@code |F|} 可以到 {@code 2^2076}。一旦把指数压平，{@code D} 按三次方缩，{@code Q} 掉几个量级，证书变成假的。
     */
    private static int farlands$log2D(Binary1280 scaled, int bits) {
        if (scaled.compareTo(INT32_MIN) > 0 && scaled.compareTo(INT32_MAX) < 0) {
            return 0;
        }
        return Math.max(bits, 31) + 1;
    }
}
