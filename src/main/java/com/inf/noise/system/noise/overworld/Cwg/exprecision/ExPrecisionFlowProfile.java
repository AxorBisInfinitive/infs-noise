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
 * D[i] = 该轴在 int32 内 ? 1 : 2^(max(b,31)+1)        b 取自 |floor(F)| 的位长
 * W[i] = 该轴在 int32 内 ? 4 : 16 D[i]^3
 * G    = 4 max(D)
 * Q[k] = G * product(2 W[i]) * 2^(1-k)
 * </pre>
 *
 * <p>
 * 位长必须取绝对值再取：{@code Int1024.bitLength} 是补码语义，负数的结果比 {@code |F|} 的位长小，直接用会让
 * {@code D} 小一半、{@code Q} 小八倍，证书静默失效。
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
        ExPrecisionFlowNoise.Parameters parameters = owner.flow().parameters();
        this.octaves = parameters.octaves();
        boolean withoutVertical = parameters.frequencyY().isZero();
        this.coordinates = new Binary1280[this.octaves][3];
        this.bounds = new Binary1280[this.octaves];
        Binary1280 scaledX = Binary1280.of(x).multiply(parameters.frequencyX());
        Binary1280 scaledY = withoutVertical ? ZERO : Binary1280.of(y).multiply(parameters.frequencyY());
        Binary1280 scaledZ = Binary1280.of(z).multiply(parameters.frequencyZ());
        for (int k = 0; k < this.octaves; k++) {
            this.coordinates[k][0] = scaledX;
            this.coordinates[k][1] = scaledY;
            this.coordinates[k][2] = scaledZ;
            this.bounds[k] = farlands$bound(scaledX, scaledY, scaledZ, k, withoutVertical);
            scaledX = scaledX.multiply(parameters.lacunarity());
            scaledY = scaledY.multiply(parameters.lacunarity());
            scaledZ = scaledZ.multiply(parameters.lacunarity());
        }
    }

    int octaves() {
        return this.octaves;
    }

    /** 一阶的区间半径。 */
    private static Binary1280 farlands$bound(Binary1280 scaledX, Binary1280 scaledY, Binary1280 scaledZ,
            int octave, boolean withoutVertical) {
        int logDx = farlands$log2D(scaledX);
        int logDy = withoutVertical ? 0 : farlands$log2D(scaledY);
        int logDz = farlands$log2D(scaledZ);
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
     * <p>位长先取绝对值：{@code bitLength} 是补码语义，负数会少一格。钳到 1024 是因为 {@code abs} 在
     * {@code Int1024.MIN_VALUE} 上回绕，而那一位对应 {@code |F| >= 2^1023}，取 1024 已足够包住。
     */
    private static int farlands$log2D(Binary1280 scaled) {
        if (scaled.compareTo(INT32_MIN) > 0 && scaled.compareTo(INT32_MAX) < 0) {
            return 0;
        }
        int bits = Int1024.abs(Int1024.ofFloor(scaled)).bitLength();
        if (bits > 1024) {
            bits = 1024;
        }
        return Math.max(bits, 31) + 1;
    }
}
