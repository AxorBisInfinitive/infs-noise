package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import java.util.HashMap;
import java.util.Map;

import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;
import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise.AxisSample;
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

    /** 未折叠的段内按轴坐标缓存，同一缓存只服务前奏参数一致的路。 */
    static final class Axes {

        private final ExPrecisionFlowNoise.Parameters parameters;
        private final ExPrecisionCwgNoise.AxisBits frequencyBits;
        private final Map<Int1024, Axis> xs = new HashMap<>();
        private final Map<Int1024, Axis> ys = new HashMap<>();
        private final Map<Int1024, Axis> zs = new HashMap<>();
        private final boolean zeroVertical;
        private final boolean withoutVertical;

        Axes(ExPrecisionCwgNoise owner) {
            this.parameters = owner.flow().parameters();
            this.frequencyBits = owner.frequencyBits();
            this.zeroVertical = this.parameters.frequencyY().isZero();
            this.withoutVertical = this.parameters.frequencyY().compareTo(ZERO) == 0;
        }

        static Axes[] forDensity(ExPrecisionCwgSimulationDensity density) {
            ExPrecisionCwgNoise low = density.lowNoise();
            ExPrecisionCwgNoise high = density.highNoise();
            Axes lowAxes = new Axes(low);
            Axes highAxes = low.flow().sharesPreludeWith(high.flow()) ? lowAxes : new Axes(high);
            return new Axes[] { new Axes(density.selectorNoise()), lowAxes, highAxes,
                    new Axes(density.depthNoise()) };
        }

        ExPrecisionFlowProfile profile(Int1024 x, Int1024 y, Int1024 z, int stop) {
            Axis axisX = this.xs.computeIfAbsent(x, coordinate ->
                    new Axis(coordinate, this.parameters.frequencyX(), this.frequencyBits.x(), this.parameters));
            Axis axisY = this.ys.computeIfAbsent(this.withoutVertical ? Int1024.ZERO : y, coordinate ->
                    new Axis(coordinate, this.parameters.frequencyY(),
                            this.frequencyBits.y(), this.parameters));
            Axis axisZ = this.zs.computeIfAbsent(z, coordinate ->
                    new Axis(coordinate, this.parameters.frequencyZ(), this.frequencyBits.z(), this.parameters));
            return new ExPrecisionFlowProfile(axisX, axisY, axisZ, Math.min(stop, this.parameters.octaves()),
                    this.zeroVertical, this.withoutVertical);
        }
    }

    private static final class Axis {

        private final Binary1280 lacunarity;
        private final boolean fold;
        private final Binary1280[] scaled;
        private final int bits;
        private int lastScaled;
        private AxisSample[] samples;
        private Binary1280[] folded;

        Axis(Int1024 coordinate, Binary1280 frequency, int frequencyBits,
                ExPrecisionFlowNoise.Parameters parameters) {
            this.lacunarity = parameters.lacunarity();
            this.fold = parameters.foldCoordinates();
            this.scaled = new Binary1280[parameters.octaves()];
            this.scaled[0] = Binary1280.of(coordinate).multiply(frequency);
            this.bits = farlands$coordinateBits(coordinate) + frequencyBits;
        }

        private Binary1280 scaled(int octave) {
            while (this.lastScaled < octave) {
                int next = this.lastScaled + 1;
                this.scaled[next] = this.scaled[this.lastScaled].multiply(this.lacunarity);
                this.lastScaled = next;
            }
            return this.scaled[octave];
        }

        int log2D(int octave) {
            return farlands$log2D(this.scaled(octave), this.bits + octave);
        }

        AxisSample sample(int octave) {
            if (this.samples == null) {
                this.samples = new AxisSample[this.scaled.length];
            }
            AxisSample sample = this.samples[octave];
            if (sample == null) {
                sample = ExPrecisionFlowNoise.prepareAxis(this.coordinate(octave));
                this.samples[octave] = sample;
            }
            return sample;
        }

        Binary1280 coordinate(int octave) {
            if (!this.fold) {
                return this.scaled(octave);
            }
            if (this.folded == null) {
                this.folded = new Binary1280[this.scaled.length];
            }
            Binary1280 value = this.folded[octave];
            if (value == null) {
                value = ExPrecisionFlowNoise.fold(this.scaled(octave));
                this.folded[octave] = value;
            }
            return value;
        }
    }

    private final Axis x;
    private final Axis y;
    private final Axis z;
    private final int octaves;
    private final boolean zeroVertical;
    private final boolean withoutVertical;
    private SessionBounds sessionBounds;

    record SessionBounds(Binary1280[] radii, Binary1280 low, Binary1280 high) {
    }

    private ExPrecisionFlowProfile(Axis x, Axis y, Axis z, int octaves, boolean zeroVertical,
            boolean withoutVertical) {
        this.x = x;
        this.y = y;
        this.z = z;
        this.octaves = octaves;
        this.zeroVertical = zeroVertical;
        this.withoutVertical = withoutVertical;
    }

    int octaves() {
        return this.octaves;
    }

    Binary1280 body(ExPrecisionFlowNoise flow, int octave, ExPrecisionFlowNoise.Octave scratch) {
        return flow.octaveBodyFor(this.x.sample(octave), this.withoutVertical ? null : this.y.sample(octave),
                this.z.sample(octave), octave, scratch);
    }

    Binary1280[] bodies(ExPrecisionFlowNoise left, ExPrecisionFlowNoise right, int octave,
            ExPrecisionFlowNoise.Octave scratch) {
        return ExPrecisionFlowNoise.octaveBodiesFor(left, right, this.x.sample(octave),
                this.withoutVertical ? null : this.y.sample(octave), this.z.sample(octave), octave, scratch);
    }

    SessionBounds sessionBounds() {
        if (this.sessionBounds == null) {
            Binary1280[] radii = new Binary1280[this.octaves];
            Binary1280[] initial = this.initialBounds(radii);
            this.sessionBounds = new SessionBounds(radii, initial[0], initial[1]);
        }
        return this.sessionBounds;
    }

    Binary1280[] initialBounds(Binary1280[] terms) {
        Binary1280 low = ZERO;
        Binary1280 high = ZERO;
        for (int octave = 0; octave < this.octaves; octave++) {
            Binary1280 bound = this.bound(octave);
            if (terms != null) {
                terms[octave] = bound;
            }
            low = low.subtract(bound);
            high = high.add(bound);
        }
        return new Binary1280[] { low, high };
    }

    AxisSample xSample(int octave) { return this.x.sample(octave); }

    AxisSample ySample(int octave) { return this.withoutVertical ? null : this.y.sample(octave); }

    AxisSample zSample(int octave) { return this.z.sample(octave); }

    Binary1280 xCoordinate(int octave) { return this.x.coordinate(octave); }

    Binary1280 yCoordinate(int octave) { return this.withoutVertical ? ZERO : this.y.coordinate(octave); }

    Binary1280 zCoordinate(int octave) { return this.z.coordinate(octave); }

    static Binary1280 weighted(Binary1280 body, int octave) {
        return body.multiply(Binary1280.scalb(ONE, -(long) octave));
    }

    private Binary1280 bound(int octave) {
        int logDx = this.x.log2D(octave);
        int logDy = this.zeroVertical ? 0 : this.y.log2D(octave);
        int logDz = this.z.log2D(octave);
        int exponent = farlands$axisTerm(logDx) + farlands$axisTerm(logDy) + farlands$axisTerm(logDz);
        int maxLogD = Math.max(Math.max(logDx, logDy), logDz);
        return Binary1280.scalb(ONE, (long) exponent + maxLogD + 3L - octave);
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
