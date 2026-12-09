package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import com.inf.noise.system.noise.overworld.Cwg.CwgNoise;
import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;
import love.crysh.long2.binaries.binary1280.Binary1280;
import love.crysh.long2.ints.Int1024;

/**
 * 精确版的 Cwg 噪声包装，与 {@link CwgNoise} 同形：同一张梯度表、同一组种子折叠、同一套归一化。
 *
 * <p>
 * 梯度表直接取 {@link CwgNoise#GRADIENTS} 并在类初始化时转成 1280 位，不重建第二份：表由固定种子
 * {@code 123456789} 与 {@code nextInt(16)} 生成，重建一份只会在有人改动其中一侧时悄悄分叉。
 *
 * <p>
 * 归一化常数仍按 double 算 {@code 2.0 / FlowNoise.maxValue(octaves, 0.5)} 再转 1280，与 double 版逐位同值，
 * 不引入第二套口径。
 */
public final class ExPrecisionCwgNoise {

    /** 与 {@link CwgNoise#GRADIENTS} 同源同值，只换了类型。 */
    private static final Binary1280[] GRADIENTS = farlands$gradients();

    /** 频率指数的二分区间。频率是正有限 double，指数必在 1024 以内；坐标与 30 阶缩放另有上限，见 {@link #frequencyBits}。 */
    private static final int MIN_EXPONENT = -1100;

    private static final int MAX_EXPONENT = 2100;

    /** 三个轴频率的 {@code ceil(log2|f|)}，每个噪声算一次，与角点无关。 */
    record AxisBits(int x, int y, int z) {
    }

    private final ExPrecisionFlowNoise noise;

    private final Binary1280 normalization;

    private final AxisBits frequencyBits;

    public ExPrecisionCwgNoise(double frequencyX, double frequencyY, double frequencyZ, int octaves, int seed,
            boolean foldCoordinates) {
        this.noise = new ExPrecisionFlowNoise(GRADIENTS,
                new ExPrecisionFlowNoise.Parameters(Binary1280.of(frequencyX), Binary1280.of(frequencyY),
                        Binary1280.of(frequencyZ), octaves, seed, foldCoordinates,
                        Binary1280.of(0.5), Binary1280.of(2.0), Binary1280.of(1.0), Binary1280.of(0.5)));
        this.normalization = Binary1280.of(2.0 / com.inf.noise.util.math.flow.noise.FlowNoise.maxValue(octaves, 0.5));
        this.frequencyBits = new AxisBits(farlands$ceilLog2(frequencyX), farlands$ceilLog2(frequencyY),
                farlands$ceilLog2(frequencyZ));
    }

    /**
     * 三个轴频率的指数上界，供区间上界按因子相加。
     *
     * <p>
     * 上界的形式是 {@code |x·f·2^k| < 2^(cb + fb + k)}，所以频率这一格只要一个整数指数。它随噪声固定，不随角点变，
     * 所以在这里算一次。零频率返回 {@link #MIN_EXPONENT}，那只表示「上界极松」，不表示会出错。
     */
    AxisBits frequencyBits() {
        return this.frequencyBits;
    }

    /** 最小整数 {@code e} 使 {@code |value| <= 2^e}。只在构造期调用，二分约十二次比较。 */
    private static int farlands$ceilLog2(double value) {
        Binary1280 magnitude = Binary1280.abs(Binary1280.of(value));
        if (magnitude.compareTo(Binary1280.scalb(Binary1280.ONE, (long) MIN_EXPONENT)) <= 0) {
            return MIN_EXPONENT;
        }
        if (magnitude.compareTo(Binary1280.scalb(Binary1280.ONE, (long) MAX_EXPONENT)) > 0) {
            // 证明域之外。openSession 会先拒掉这类参数，走不到这里。
            return MAX_EXPONENT;
        }
        int low = MIN_EXPONENT;
        int high = MAX_EXPONENT;
        while (low + 1 < high) {
            int middle = (low + high) / 2;
            if (magnitude.compareTo(Binary1280.scalb(Binary1280.ONE, (long) middle)) <= 0) {
                high = middle;
            } else {
                low = middle;
            }
        }
        return high;
    }

    /** 种子折叠，沿用 {@link CwgNoise#foldSeed}，不写第二份。 */
    public static int foldSeed(long seed) {
        return CwgNoise.foldSeed(seed);
    }

    public Binary1280 normalized(Int1024 x, Int1024 y, Int1024 z) {
        return this.normalize(this.noise.sample(x, y, z));
    }

    /** 把已经求出的原始和归一化。与 {@link #normalized} 同式，供共用前奏的成对求值使用。 */
    public Binary1280 normalize(Binary1280 sample) {
        return sample.multiply(this.normalization).subtract(Binary1280.ONE);
    }

    /** 归一化系数，恒正。供按区间的消费方把乘数换成外包。 */
    Binary1280 normalization() {
        return this.normalization;
    }

    /** 底层噪声，供 {@code ExPrecisionFlowNoise.sampleShared} 判断能否共用前奏。 */
    public ExPrecisionFlowNoise flow() {
        return this.noise;
    }

    /** 把 public 的 double 梯度表转成 1280 位。{@code of(double)} 是精确加宽，不引入舍入。 */
    private static Binary1280[] farlands$gradients() {
        double[] source = CwgNoise.GRADIENTS;
        Binary1280[] converted = new Binary1280[source.length];
        for (int i = 0; i < source.length; i++) {
            converted[i] = Binary1280.of(source[i]);
        }
        return converted;
    }
}
