package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import com.inf.farlands.simulation.int1024.noise.Density;
import com.inf.farlands.simulation.int1024.noise.ExPrecisionSectionDensity;
import com.inf.farlands.simulation.int1024.noise.ExPrecisionSectionSession;
import com.inf.farlands.simulation.int1024.noise.ExPrecisionSeparableDensity;
import com.inf.noise.system.noise.overworld.Cwg.CwgDensity;
import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;
import love.crysh.long2.binaries.binary1280.Binary1280;
import love.crysh.long2.ints.Int1024;

/**
 * 精确版的模拟 Cwg 密度链，与 {@code CwgSimulationDensity} 逐句对应，只把连续量换成 1280 位。
 *
 * <p>
 * 算子顺序是契约，与 double 版一致，颠倒会改变地形：selector 决定 low 与 high 之间的插值位置；depth 那一路先钳到
 * [-2, 1] 再按正负分两段缩放；最后整体乘 volatility、加 height、减 signum(volatility) 乘 y。
 *
 * <p>
 * <b>本类按 depth 项分解，实现 {@link ExPrecisionSeparableDensity}。</b> depth 的竖直频率恒为零，所以它在整条链里
 * 只出现在 {@code blended + depth} 这一处，与 y 无关；把它拆出去之后，采样器可以在 (x, z) 上算一次、由三个 j 复用，
 * 并且能用它的值域先做整格判定，判定成立时它一次都不算。
 *
 * <p>
 * <b>selector 的两个端点各走短路。</b> selector 先被 clamp 到 [0, 1]，默认参数下带宽只有正负 0.039，所以绝大多数
 * 采样点落在端点上：{@code s == 0} 时混合退化成 low、{@code s == 1} 时退化成 high，另一条十六阶链一次都不算。
 * {@code s == 0} 严格等价；{@code s == 1} 取 high 与原式 {@code low + (high - low)} 差不超过一个 1252 位 ulp，
 * 那一点差只在密度距零不到 1e-375 时才可能翻符号。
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
public final class ExPrecisionCwgSimulationDensity
        implements ExPrecisionSeparableDensity, ExPrecisionSectionDensity {

    private static final Binary1280 NEGATIVE_THREE_TENTHS = Binary1280.of(-0.3);

    private static final Binary1280 THREE = Binary1280.of(3.0);

    private static final Binary1280 TWO = Binary1280.of(2.0);

    private static final Binary1280 NEGATIVE_TWO = Binary1280.of(-2.0);

    private static final Binary1280 EIGHT = Binary1280.of(8.0);

    /** 源码是 {@code 2.0 * 2.0 * 1.4}，按同一表达式折叠，不写字面量。 */
    private static final Binary1280 NEGATIVE_DEPTH_DIVISOR = Binary1280.of(2.0 * 2.0 * 1.4);

    /** 源码是 {@code 0.2 * 17.0 / 64.0}，按同一表达式折叠。 */
    private static final Binary1280 DEPTH_SCALE = Binary1280.of(0.2 * 17.0 / 64.0);

    /**
     * depth 项值域的外扩量。
     *
     * <p>
     * 端点由同一条链的折算算出来，除法会差若干 1252 位 ulp，所以向外补一个量级远大于 ulp、又远小于区间宽度
     * {@code 0.019} 的常数。区间只作判据，宽一点只是少判几格。
     */
    private static final Binary1280 DEPTH_PAD = Binary1280.of(1.0E-30);

    /** depth 项可能取到的最小值，{@code -2 / 5.6 * scale} 再向外补。 */
    private static final Binary1280 DEPTH_MIN =
            NEGATIVE_TWO.divide(NEGATIVE_DEPTH_DIVISOR).multiply(DEPTH_SCALE).subtract(DEPTH_PAD);

    /** depth 项可能取到的最大值，{@code 1 / 8 * scale} 再向外补。 */
    private static final Binary1280 DEPTH_MAX = Binary1280.ONE.divide(EIGHT).multiply(DEPTH_SCALE).add(DEPTH_PAD);

    /** 与 double 版的 {@code minValue}/{@code maxValue} 同值，避免桥接处变成无穷。 */
    private static final Binary1280 BOUND = Binary1280.of(1.0E300);

    /** 密度链的算子参数，与 {@link CwgDensity.Ops} 逐项对应，构造时一次转换。会话与本类共用同一份。 */
    record ExOps(Binary1280 selectorFactor, Binary1280 selectorOffset, Binary1280 lowFactor,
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

    /** 与 {@code combine(computeRemaining, computeSeparable, y)} 逐位相同。 */
    @Override
    public Binary1280 computeExact(Int1024 x, Int1024 y, Int1024 z) {
        return this.combine(this.computeRemaining(x, y, z), this.computeSeparable(x, z), y);
    }

    /**
     * depth 项，整条链里唯一与 y 无关的部分。
     *
     * <p>
     * depth 噪声的竖直频率为零，取 {@code Int1024.ZERO} 作 y 只是为了让接口成形，它不参与任何运算。
     *
     * <p>
     * 入参是原始归一化噪声，变换全在 {@link #separableOf} 里。
     */
    @Override
    public Binary1280 computeSeparable(Int1024 x, Int1024 z) {
        return separableOf(this.depth.normalized(x, Int1024.ZERO, z));
    }

    /**
     * depth 项的全部变换，唯一实现处。入参是原始归一化噪声，不是变换后的值。
     *
     * <p>
     * {@link #combine} 的第二个形参要的是本方法的产出。曾经有第二个调用点把原始噪声直接当变换后的值传进去，整条 depth
     * 链因此被跳过；把变换收在这里之后，这条链只有一个入口，另一个调用点想绕也绕不开。
     */
    Binary1280 separableOf(Binary1280 normalizedDepth) {
        Binary1280 value = normalizedDepth.multiply(this.ops.depthFactor()).add(this.ops.depthOffset());
        if (value.compareTo(Binary1280.ZERO) < 0) {
            value = value.multiply(NEGATIVE_THREE_TENTHS);
        }
        value = value.multiply(THREE).subtract(TWO);
        value = farlands$clamp(value, NEGATIVE_TWO, Binary1280.ONE);
        return depthTail(value);
    }

    /**
     * 钳到 {@code [-2, 1]} 之后的尾部：负支除 {@code 2*2*1.4}、正支除 {@code 8}、零不动，再乘 {@code 0.2*17/64}。
     *
     * <p>
     * 逐段单调递增，所以渐进会话可以直接把它作用在区间两个端点上，不需要另写一份算式。
     */
    Binary1280 depthTail(Binary1280 value) {
        if (value.compareTo(Binary1280.ZERO) < 0) {
            value = value.divide(NEGATIVE_DEPTH_DIVISOR);
        } else if (value.compareTo(Binary1280.ZERO) > 0) {
            value = value.divide(EIGHT);
        }
        return value.multiply(DEPTH_SCALE);
    }

    /** 算子参数，供角点按源码顺序做区间传播。 */
    ExOps ops() {
        return this.ops;
    }

    ExPrecisionCwgNoise selectorNoise() {
        return this.selector;
    }

    ExPrecisionCwgNoise lowNoise() {
        return this.low;
    }

    ExPrecisionCwgNoise highNoise() {
        return this.high;
    }

    ExPrecisionCwgNoise depthNoise() {
        return this.depth;
    }

    /**
     * 为一个 section 打开渐进会话。
     *
     * <p>
     * 参数超出本实现的证明域时返回 {@code null}，采样器随即走原来的两档：折叠开启、阶数不在 1 到 30、任一路频率非有限，
     * 三条都拒绝。折叠被拒绝是因为首版只在未折叠坐标上给出了界，折叠之后必须重新定界。
     */
    @Override
    public ExPrecisionSectionSession openSession(Int1024 originX, Int1024 originY, Int1024 originZ,
            int cellWidth, int cellHeight) {
        if (!farlands$inProofDomain(this.selector) || !farlands$inProofDomain(this.low)
                || !farlands$inProofDomain(this.high) || !farlands$inProofDomain(this.depth)) {
            return null;
        }
        return new ExPrecisionCwgSectionSession(this, originX, originY, originZ, cellWidth, cellHeight);
    }

    /** 单路噪声是否落在证明域内。 */
    private static boolean farlands$inProofDomain(ExPrecisionCwgNoise noise) {
        ExPrecisionFlowNoise.Parameters parameters = noise.flow().parameters();
        if (parameters.foldCoordinates()) {
            return false;
        }
        if (parameters.octaves() < 1 || parameters.octaves() > 30) {
            return false;
        }
        return parameters.frequencyX().isFinite() && parameters.frequencyY().isFinite()
                && parameters.frequencyZ().isFinite();
    }

    /**
     * 除 depth 项以外的全部内容，即 {@code low} 与 {@code high} 按 selector 的混合。
     *
     * <p>
     * 三个归一化值按 {@link NormalizedSource} 延迟取：selector 落在端点时只算需要的那一条，十六阶的另一条一次不算。
     * low 与 high 频率、阶数全同时共用一份前奏。
     */
    @Override
    public Binary1280 computeRemaining(Int1024 x, Int1024 y, Int1024 z) {
        Binary1280[] shared = new Binary1280[2];
        return this.remainingOf(() -> this.selector.normalized(x, y, z),
                () -> {
                    farlands$pair(x, y, z, shared);
                    return shared[0];
                },
                () -> {
                    farlands$pair(x, y, z, shared);
                    return shared[1];
                });
    }

    /** low 与 high 的归一化值，共用一次前奏；写进 {@code shared} 后两侧都取它。 */
    private void farlands$pair(Int1024 x, Int1024 y, Int1024 z, Binary1280[] shared) {
        if (shared[0] != null) {
            return;
        }
        if (this.sharePrelude) {
            Binary1280[] pair = ExPrecisionFlowNoise.sampleShared(this.low.flow(), this.high.flow(), x, y, z);
            shared[0] = this.low.normalize(pair[0]);
            shared[1] = this.high.normalize(pair[1]);
        } else {
            shared[0] = this.low.normalized(x, y, z);
            shared[1] = this.high.normalized(x, y, z);
        }
    }

    /**
     * 混合的唯一一份算式：clamp selector、按端点短路、内区 {@code L + S * (H - L)}。
     *
     * <p>
     * 精确装配与按坐标求值都调它，所以「两条路径逐位相同」是结构性质，不是被测出来的。三个入参是已经过
     * {@code normalized} 的值，本方法只做乘因子、加偏移与混合。
     */
    Binary1280 remainingOf(NormalizedSource selector, NormalizedSource low, NormalizedSource high) {
        Binary1280 selectorValue = farlands$clamp(
                selector.normalized().multiply(this.ops.selectorFactor()).add(this.ops.selectorOffset()),
                Binary1280.ZERO, Binary1280.ONE);
        if (selectorValue.compareTo(Binary1280.ZERO) <= 0) {
            return low.normalized().multiply(this.ops.lowFactor()).add(this.ops.lowOffset());
        }
        if (selectorValue.compareTo(Binary1280.ONE) >= 0) {
            return high.normalized().multiply(this.ops.highFactor()).add(this.ops.highOffset());
        }
        Binary1280 lowValue = low.normalized().multiply(this.ops.lowFactor()).add(this.ops.lowOffset());
        Binary1280 highValue = high.normalized().multiply(this.ops.highFactor()).add(this.ops.highOffset());
        return lowValue.add(selectorValue.multiply(highValue.subtract(lowValue)));
    }

    /** 一路噪声的归一化值来源。存在的理由是让 selector 的两端短路保持惰性。 */
    @FunctionalInterface
    interface NormalizedSource {

        Binary1280 normalized();
    }

    /**
     * 合成最终密度。
     *
     * <p>
     * {@code remaining} 是 {@link #remainingOf} 的产出，{@code separable} 必须是 {@link #separableOf} 或
     * {@link #computeSeparable} 的产出，也就是<b>已经变换完</b>的 depth 项。传原始归一化噪声进来不会报错，只会静默
     * 跳过整条 depth 链。
     */
    @Override
    public Binary1280 combine(Binary1280 remaining, Binary1280 separable, Int1024 y) {
        Binary1280 yValue = Binary1280.of(y);
        Binary1280 volatility = farlands$volatility(yValue);
        Binary1280 sign = farlands$signum(volatility);
        return remaining.add(separable).multiply(volatility).add(this.height)
                .subtract(sign.multiply(yValue));
    }

    /**
     * {@code combine} 在 depth 项取遍值域时的区间。
     *
     * <p>
     * 两个端点各自调用<b>同一个</b> {@code combine}，不是先算尾项再拼：{@code (x + h) - s} 与
     * {@code x + (h - s)} 在 1280 位里能差一个 ulp，而那个差足以让区间与真值分居零的两侧。
     * 由 {@code d -> combine(remaining, d, y)} 对 d 单调（加法与乘法都单调，volatility 为负时反向），两个端点的结果
     * 因此夹住值域内的一切 d。
     *
     * <p>
     * volatility 为零时两个端点自然都等于 {@code height}：{@code (remaining + d) * 0} 得零、{@code signum(0)} 也是零。
     */
    @Override
    public void combineBounds(Binary1280 remaining, Int1024 y, Binary1280[] out) {
        Binary1280 atMin = this.combine(remaining, DEPTH_MIN, y);
        Binary1280 atMax = this.combine(remaining, DEPTH_MAX, y);
        if (atMin.compareTo(atMax) <= 0) {
            out[0] = atMin;
            out[1] = atMax;
        } else {
            out[0] = atMax;
            out[1] = atMin;
        }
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

    /**
     * 波动系数，y 的分段常数：低于 height 时乘一个特殊系数，等于 {@code CwgSimulationDensity} 的
     * {@code if (height > y) variation *= specialHeightVariationFactor}。
     */
    private Binary1280 farlands$volatility(Binary1280 yValue) {
        Binary1280 variationValue = this.variation;
        if (this.height.compareTo(yValue) > 0) {
            variationValue = variationValue.multiply(this.ops.specialHeightVariationFactor());
        }
        return variationValue.multiply(this.ops.heightVariationFactor()).add(this.ops.heightVariationOffset());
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
