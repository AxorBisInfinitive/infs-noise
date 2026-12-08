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

    private final ExPrecisionFlowNoise noise;

    private final Binary1280 normalization;

    public ExPrecisionCwgNoise(double frequencyX, double frequencyY, double frequencyZ, int octaves, int seed,
            boolean foldCoordinates) {
        this.noise = new ExPrecisionFlowNoise(GRADIENTS,
                new ExPrecisionFlowNoise.Parameters(Binary1280.of(frequencyX), Binary1280.of(frequencyY),
                        Binary1280.of(frequencyZ), octaves, seed, foldCoordinates,
                        Binary1280.of(0.5), Binary1280.of(2.0), Binary1280.of(1.0), Binary1280.of(0.5)));
        this.normalization = Binary1280.of(2.0 / com.inf.noise.util.math.flow.noise.FlowNoise.maxValue(octaves, 0.5));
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
