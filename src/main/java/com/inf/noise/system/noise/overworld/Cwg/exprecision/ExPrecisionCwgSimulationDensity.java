package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import com.inf.farlands.simulation.int1024.noise.Density;
import com.inf.farlands.simulation.int1024.noise.ExPrecisionInterpolatedDensity;
import com.inf.noise.system.noise.overworld.Cwg.CwgDensity;
import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;
import love.crysh.long2.binaries.binary1280.Binary1280;
import love.crysh.long2.ints.Int1024;

/**
 * 精确版的模拟 Cwg 密度链，与 {@code CwgSimulationDensity} 逐句对应，只把连续量换成 1280 位。
 *
 * <p>
 * 算子顺序是契约，与 double 版一致，颠倒会改变地形：selector 决定 low 与 high 之间的插值位置；depth 那一路先钳到
 * [-2, 1] 再按正负分两段缩放；最后整体乘 volatility、加 height、减 signum(volatility) 乘 y。depth 的缩放必须先
 * 钳后分，钳在分之后会让干燥侧的系数落到湿润侧。
 *
 * <p>
 * 常数一律由同一批 double 表达式算出来再转：{@code 2.0 * 2.0 * 1.4} 与 {@code 0.2 * 17.0 / 64.0} 在双精度里各有
 * 自己的末位，手抄十进制会在末位差一位。{@code of(double)} 是精确加宽。
 *
 * <p>
 * 与 double 版不逐位相同：连续量全换了位宽，同一坐标下两版的密度可能有末位差异。同构的是机制：同一个格点饱和、
 * 同一个 {@code x1} 回绕、同一张梯度表与同一组哈希，因此穹顶仍是同一张平面。
 *
 * <p>
 * 无状态：字段构造后只读，实例被多个填充任务共享。
 */
public final class ExPrecisionCwgSimulationDensity implements ExPrecisionInterpolatedDensity {

    private static final Binary1280 NEGATIVE_THREE_TENTHS = Binary1280.of(-0.3);

    private static final Binary1280 THREE = Binary1280.of(3.0);

    private static final Binary1280 TWO = Binary1280.of(2.0);

    private static final Binary1280 NEGATIVE_TWO = Binary1280.of(-2.0);

    private static final Binary1280 EIGHT = Binary1280.of(8.0);

    /** 源码是 {@code 2.0 * 2.0 * 1.4}，按同一表达式折叠，不写字面量。 */
    private static final Binary1280 NEGATIVE_DEPTH_DIVISOR = Binary1280.of(2.0 * 2.0 * 1.4);

    /** 源码是 {@code 0.2 * 17.0 / 64.0}，按同一表达式折叠。 */
    private static final Binary1280 DEPTH_SCALE = Binary1280.of(0.2 * 17.0 / 64.0);

    /** 与 double 版的 {@code minValue}/{@code maxValue} 同值，避免桥接处变成无穷。 */
    private static final Binary1280 BOUND = Binary1280.of(1.0E300);

    /** 密度链的算子参数，与 {@link CwgDensity.Ops} 逐项对应，构造时一次转换。 */
    private record ExOps(Binary1280 selectorFactor, Binary1280 selectorOffset, Binary1280 lowFactor,
            Binary1280 lowOffset, Binary1280 highFactor, Binary1280 highOffset, Binary1280 depthFactor,
            Binary1280 depthOffset, Binary1280 heightFactor, Binary1280 heightOffset,
            Binary1280 heightVariationFactor, Binary1280 heightVariationOffset,
            Binary1280 specialHeightVariationFactor) {

        static ExOps of(CwgDensity.Ops ops) {
            return new ExOps(Binary1280.of(ops.selectorFactor()), Binary1280.of(ops.selectorOffset()),
                    Binary1280.of(ops.lowFactor()), Binary1280.of(ops.lowOffset()),
                    Binary1280.of(ops.highFactor()), Binary1280.of(ops.highOffset()),
                    Binary1280.of(ops.depthFactor()), Binary1280.of(ops.depthOffset()),
                    Binary1280.of(ops.heightFactor()), Binary1280.of(ops.heightOffset()),
                    Binary1280.of(ops.heightVariationFactor()), Binary1280.of(ops.heightVariationOffset()),
                    Binary1280.of(ops.specialHeightVariationFactor()));
        }
    }

    private final ExPrecisionCwgNoise selector;

    private final ExPrecisionCwgNoise low;

    private final ExPrecisionCwgNoise high;

    private final ExPrecisionCwgNoise depth;

    private final ExOps ops;

    /** 高度基线，与 double 版同式：{@code heightSource * heightFactor + heightOffset}，输入是常量。 */
    private final Binary1280 height;

    /** 波动基线的绝对值，与 double 版同式：{@code abs(factorSource)}。 */
    private final Binary1280 variation;

    /**
     * low 与 high 能否共用前奏。
     *
     * <p>
     * 判据是两路的频率、阶数、折叠、{@code persistence}、{@code lacunarity} 全同，只有种子不同。默认参数下成立；
     * 用户在创建世界界面把两条频率改成不同值时自动不成立，退回各自独立求值，不会算错。
     */
    private final boolean sharePrelude;

    public ExPrecisionCwgSimulationDensity(ExPrecisionCwgNoise selector, ExPrecisionCwgNoise low,
            ExPrecisionCwgNoise high, ExPrecisionCwgNoise depth, double heightSource, double factorSource,
            CwgDensity.Ops ops) {
        this.selector = selector;
        this.low = low;
        this.high = high;
        this.depth = depth;
        this.ops = ExOps.of(ops);
        this.height = Binary1280.of(heightSource).multiply(this.ops.heightFactor()).add(this.ops.heightOffset());
        this.variation = Binary1280.abs(Binary1280.of(factorSource));
        this.sharePrelude = low.flow().sharesPreludeWith(high.flow());
    }

    @Override
    public Binary1280 computeExact(Int1024 x, Int1024 y, Int1024 z) {
        Binary1280 selectorValue = farlands$clamp(
                this.selector.normalized(x, y, z).multiply(this.ops.selectorFactor()).add(this.ops.selectorOffset()),
                Binary1280.ZERO, Binary1280.ONE);

        Binary1280 lowNormalized;
        Binary1280 highNormalized;
        if (this.sharePrelude) {
            // low 与 high 频率、阶数全同，只有种子不同：八度循环、格点、权重共用一份前奏。
            Binary1280[] pair = ExPrecisionFlowNoise.sampleShared(this.low.flow(), this.high.flow(), x, y, z);
            lowNormalized = this.low.normalize(pair[0]);
            highNormalized = this.high.normalize(pair[1]);
        } else {
            lowNormalized = this.low.normalized(x, y, z);
            highNormalized = this.high.normalized(x, y, z);
        }
        Binary1280 lowValue = lowNormalized.multiply(this.ops.lowFactor()).add(this.ops.lowOffset());
        Binary1280 highValue = highNormalized.multiply(this.ops.highFactor()).add(this.ops.highOffset());

        Binary1280 depthValue = this.depth.normalized(x, y, z).multiply(this.ops.depthFactor())
                .add(this.ops.depthOffset());
        if (depthValue.compareTo(Binary1280.ZERO) < 0) {
            depthValue = depthValue.multiply(NEGATIVE_THREE_TENTHS);
        }
        depthValue = depthValue.multiply(THREE).subtract(TWO);
        depthValue = farlands$clamp(depthValue, NEGATIVE_TWO, Binary1280.ONE);
        if (depthValue.compareTo(Binary1280.ZERO) < 0) {
            depthValue = depthValue.divide(NEGATIVE_DEPTH_DIVISOR);
        } else if (depthValue.compareTo(Binary1280.ZERO) > 0) {
            depthValue = depthValue.divide(EIGHT);
        }
        depthValue = depthValue.multiply(DEPTH_SCALE);

        Binary1280 yValue = Binary1280.of(y);
        Binary1280 heightValue = this.height;
        Binary1280 variationValue = this.variation;
        if (heightValue.compareTo(yValue) > 0) {
            variationValue = variationValue.multiply(this.ops.specialHeightVariationFactor());
        }
        Binary1280 volatility = variationValue.multiply(this.ops.heightVariationFactor())
                .add(this.ops.heightVariationOffset());

        Binary1280 blended = lowValue.add(selectorValue.multiply(highValue.subtract(lowValue)));
        Binary1280 sign = farlands$signum(volatility);
        return blended.add(depthValue).multiply(volatility).add(heightValue)
                .subtract(sign.multiply(yValue));
    }

    @Override
    public Binary1280 minExact() {
        return BOUND.negate();
    }

    @Override
    public Binary1280 maxExact() {
        return BOUND;
    }

    /** 叶子密度没有 `Density` 子节点，与 `CwgSimulationDensity` 同式：把自身交给 visitor。 */
    @Override
    public Density mapAll(Visitor visitor) {
        return visitor.apply(this);
    }

    private static Binary1280 farlands$clamp(Binary1280 value, Binary1280 min, Binary1280 max) {
        if (value.compareTo(min) < 0) {
            return min;
        }
        return value.compareTo(max) > 0 ? max : value;
    }

    /** 与 {@code Math.signum} 同义：正一、负一、零对应零。零值返回 0 而不是正负一，否则最后一项会多减一次 y。 */
    private static Binary1280 farlands$signum(Binary1280 value) {
        int compared = value.compareTo(Binary1280.ZERO);
        if (compared > 0) {
            return Binary1280.ONE;
        }
        return compared < 0 ? Binary1280.ONE.negate() : Binary1280.ZERO;
    }
}
