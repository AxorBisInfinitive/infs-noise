package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import com.inf.farlands.simulation.int1024.noise.Density;
import com.inf.farlands.simulation.int1024.noise.ExPrecisionMaskDensity;
import com.inf.farlands.simulation.int1024.noise.ExPrecisionSectionDensity;
import com.inf.farlands.simulation.int1024.noise.ExPrecisionSectionSession;
import com.inf.farlands.simulation.int1024.noise.ExPrecisionSeparableDensity;
import com.inf.noise.system.noise.overworld.Cwg.CwgDensity;
import com.inf.noise.util.math.dyadic.Interval53;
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
        implements ExPrecisionSeparableDensity, ExPrecisionSectionDensity, ExPrecisionMaskDensity {

    /** 冻结多项式的掩码入口。首次取用时建，缓存在密度实例上，按世界配置长活。 */
    private volatile ExPrecisionCwgMask mask;

    /** 负支除数的倒数，供区间版 depth 尾部用；除法只在这里做一次。 */
    private static final Binary1280 NEGATIVE_DEPTH_RECIPROCAL = Binary1280.ONE
            .divide(Binary1280.of(2.0 * 2.0 * 1.4));

    private static final Binary1280 EIGHTH = Binary1280.ONE.divide(Binary1280.of(8.0));

    private static final Interval53.Interval ONE_INTERVAL = Interval53.point(Binary1280.ONE);

    private static final Interval53.Interval ZERO_INTERVAL = Interval53.point(Binary1280.ZERO);

    private static final Interval53.Interval NEGATIVE_TWO_INTERVAL = Interval53.point(-2L);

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
    private final boolean certifiable;
    private final boolean batchable;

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
        this.certifiable = farlands$inProofDomain(selector) && farlands$inProofDomain(low)
                && farlands$inProofDomain(high) && farlands$inProofDomain(depth)
                && depth.flow().parameters().frequencyY().compareTo(Binary1280.ZERO) == 0;
        this.batchable = finiteFrequencies(selector) && finiteFrequencies(low)
                && finiteFrequencies(high) && finiteFrequencies(depth)
                && (!this.sharePrelude || !low.flow().parameters().frequencyY().isZero());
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
        if (!this.certifiable || !this.batchable) {
            return null;
        }
        return new ExPrecisionCwgSectionSession(this, originX, originY, originZ, cellWidth, cellHeight);
    }

    @Override
    public ExPrecisionSectionSession openExactSession(Int1024 originX, Int1024 originY, Int1024 originZ,
            int cellWidth, int cellHeight) {
        if (!this.batchable) {
            return null;
        }
        return new ExPrecisionCwgSectionSession(this, originX, originY, originZ, cellWidth, cellHeight);
    }

    private static boolean finiteFrequencies(ExPrecisionCwgNoise noise) {
        ExPrecisionFlowNoise.Parameters parameters = noise.flow().parameters();
        return parameters.frequencyX().isFinite() && parameters.frequencyY().isFinite()
                && parameters.frequencyZ().isFinite();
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
        return finiteFrequencies(noise);
    }

    /**
     * 除 depth 项以外的全部内容，即 {@code low} 与 {@code high} 按 selector 的混合。
     *
     * <p>
     * selector 落在端点时只算选中的一路；内区且 low 与 high 参数一致时才成对求值。
     */
    @Override
    public Binary1280 computeRemaining(Int1024 x, Int1024 y, Int1024 z) {
        Binary1280 selectorValue = this.selectorOf(this.selector.normalized(x, y, z));
        if (selectorValue.compareTo(Binary1280.ZERO) <= 0) {
            return this.lowOf(this.normalizedSide(this.low, x, y, z));
        }
        if (selectorValue.compareTo(Binary1280.ONE) >= 0) {
            return this.highOf(this.normalizedSide(this.high, x, y, z));
        }
        if (this.sharePrelude) {
            Binary1280[] pair = ExPrecisionFlowNoise.sampleShared(this.low.flow(), this.high.flow(), x, y, z);
            return this.mix(selectorValue, this.low.normalize(pair[0]), this.high.normalize(pair[1]));
        }
        return this.mix(selectorValue, this.low.normalized(x, y, z), this.high.normalized(x, y, z));
    }

    private Binary1280 normalizedSide(ExPrecisionCwgNoise side, Int1024 x, Int1024 y, Int1024 z) {
        if (this.sharePrelude) {
            return side.normalize(side.flow().sampleWithVerticalPrelude(x, y, z));
        }
        return side.normalized(x, y, z);
    }

    Binary1280 remainingOf(NormalizedSource selector, NormalizedSource low, NormalizedSource high) {
        Binary1280 selectorValue = this.selectorOf(selector.normalized());
        if (selectorValue.compareTo(Binary1280.ZERO) <= 0) {
            return this.lowOf(low.normalized());
        }
        if (selectorValue.compareTo(Binary1280.ONE) >= 0) {
            return this.highOf(high.normalized());
        }
        return this.mix(selectorValue, low.normalized(), high.normalized());
    }

    Binary1280 remainingFrom(Binary1280 selector, Binary1280 low, Binary1280 high) {
        if (selector.compareTo(Binary1280.ZERO) <= 0) {
            return this.lowOf(low);
        }
        if (selector.compareTo(Binary1280.ONE) >= 0) {
            return this.highOf(high);
        }
        return this.mix(selector, low, high);
    }

    Binary1280 selectorOf(Binary1280 normalized) {
        return farlands$clamp(normalized.multiply(this.ops.selectorFactor()).add(this.ops.selectorOffset()),
                Binary1280.ZERO, Binary1280.ONE);
    }

    private Binary1280 lowOf(Binary1280 normalized) {
        return normalized.multiply(this.ops.lowFactor()).add(this.ops.lowOffset());
    }

    private Binary1280 highOf(Binary1280 normalized) {
        return normalized.multiply(this.ops.highFactor()).add(this.ops.highOffset());
    }

    private Binary1280 mix(Binary1280 selector, Binary1280 low, Binary1280 high) {
        Binary1280 lowValue = this.lowOf(low);
        Binary1280 highValue = this.highOf(high);
        return lowValue.add(selector.multiply(highValue.subtract(lowValue)));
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
        return this.combine(remaining, separable, this.yTerms(y));
    }

    record YTerms(Binary1280 volatility, Binary1280 signedY) {
    }

    YTerms yTerms(Int1024 y) {
        Binary1280 yValue = Binary1280.of(y);
        Binary1280 volatility = farlands$volatility(yValue);
        return new YTerms(volatility, farlands$signum(volatility).multiply(yValue));
    }

    Binary1280 combine(Binary1280 remaining, Binary1280 separable, YTerms y) {
        return remaining.add(separable).multiply(y.volatility()).add(this.height).subtract(y.signedY());
    }

    /**
     * {@code combine} 在 depth 项取遍值域时的区间。
     *
     * <p>
     * 两个端点各自调用<b>同一个</b> {@code combine}，不是先算尾项再拼：{@code (x + h) - s} 与
     * {@code x + (h - s)} 在 1280 位里能差一个 ulp，而那个差足以让区间与真值分居零的两侧。
     * 由 {@code d -> combine(remaining, d, y)} 对 d 单调，加法和乘法都单调，volatility 为负时反向，两个端点的结果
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

    // ---- 区间版：供冻结多项式掩码使用，与上面三个点值方法逐句同式 ----

    record IntervalOps(Interval53.Interval selectorFactor, Interval53.Interval selectorOffset,
            Interval53.Interval lowFactor, Interval53.Interval lowOffset,
            Interval53.Interval highFactor, Interval53.Interval highOffset,
            Interval53.Interval depthFactor, Interval53.Interval depthOffset, Interval53.Interval height) {
    }

    IntervalOps intervalOps() {
        return new IntervalOps(Interval53.spanOf(this.ops.selectorFactor()), Interval53.spanOf(this.ops.selectorOffset()),
                Interval53.spanOf(this.ops.lowFactor()), Interval53.spanOf(this.ops.lowOffset()),
                Interval53.spanOf(this.ops.highFactor()), Interval53.spanOf(this.ops.highOffset()),
                Interval53.spanOf(this.ops.depthFactor()), Interval53.spanOf(this.ops.depthOffset()),
                Interval53.spanOf(this.height));
    }

    Interval53.Interval selectorInterval(Interval53.Interval selector, IntervalOps intervalOps) {
        return farlands$clampInterval(selector.multiply(intervalOps.selectorFactor()).add(intervalOps.selectorOffset()),
                ZERO_INTERVAL, ONE_INTERVAL);
    }

    Interval53.Interval remainingInterval(Interval53.Interval selectorValue, Interval53.Interval low,
            Interval53.Interval high, IntervalOps intervalOps) {
        if (selectorValue.high().signum() <= 0) {
            return low.multiply(intervalOps.lowFactor()).add(intervalOps.lowOffset());
        }
        if (selectorValue.low().compareTo(ONE_INTERVAL.low()) >= 0) {
            return high.multiply(intervalOps.highFactor()).add(intervalOps.highOffset());
        }
        Interval53.Interval lowValue = low.multiply(intervalOps.lowFactor()).add(intervalOps.lowOffset());
        Interval53.Interval highValue = high.multiply(intervalOps.highFactor()).add(intervalOps.highOffset());
        Interval53.Interval mixed = lowValue.add(selectorValue.multiply(highValue.subtract(lowValue)));
        if (selectorValue.low().signum() <= 0) {
            mixed = mixed.hull(lowValue);
        }
        if (selectorValue.high().compareTo(ONE_INTERVAL.low()) >= 0) {
            mixed = mixed.hull(highValue);
        }
        return mixed;
    }

    boolean usesLow(Interval53.Interval selector) {
        return selector.low().compareTo(ONE_INTERVAL.low()) < 0;
    }

    boolean usesHigh(Interval53.Interval selector) {
        return selector.high().signum() > 0;
    }

    private static final Interval53.Interval DEPTH_NEGATIVE_FACTOR = Interval53.spanOf(NEGATIVE_THREE_TENTHS);
    private static final Interval53.Interval DEPTH_THREE = Interval53.spanOf(THREE);
    private static final Interval53.Interval DEPTH_TWO = Interval53.point(2L);
    private static final Interval53.Interval DEPTH_NEGATIVE_RECIPROCAL = Interval53.spanOf(NEGATIVE_DEPTH_RECIPROCAL);
    private static final Interval53.Interval DEPTH_EIGHTH = Interval53.spanOf(EIGHTH);
    private static final Interval53.Interval DEPTH_INTERVAL_SCALE = Interval53.spanOf(DEPTH_SCALE);

    /** depth 项的区间：按零分两支、钳制、分段尾部，与 {@link #separableOf} 同序。 */
    Interval53.Interval separableInterval(Interval53.Interval normalizedDepth, IntervalOps intervalOps) {
        Interval53.Interval value = normalizedDepth.multiply(intervalOps.depthFactor()).add(intervalOps.depthOffset());
        Interval53.End low = value.low();
        Interval53.End high = value.high();
        Interval53.Interval negative = null;
        Interval53.Interval positive = null;
        if (low.signum() <= 0) {
            Interval53.End upper = high.signum() <= 0 ? high : Interval53.End.ZERO;
            Interval53.End factor = DEPTH_NEGATIVE_FACTOR.low();
            negative = new Interval53.Interval(Interval53.multiply(upper, factor),
                    Interval53.multiply(low, factor));
        }
        if (high.signum() >= 0) {
            Interval53.End lower = low.signum() >= 0 ? low : Interval53.End.ZERO;
            positive = new Interval53.Interval(lower, high);
        }
        Interval53.Interval combined = negative == null ? positive
                : positive == null ? negative : negative.hull(positive);
        combined = farlands$clampInterval(
                combined.multiply(DEPTH_THREE).subtract(DEPTH_TWO), NEGATIVE_TWO_INTERVAL,
                ONE_INTERVAL);
        // 尾部对有序端点单调：负支乘 1/5.6，正支乘 1/8，零不动，再乘 DEPTH_SCALE。
        // 负支的被乘数是负数而乘数是正区间，端点要交叉配对：下界配乘数的上端，上界配它的下端。同向配对只在被乘数为正
        // 时成立，用在这里两头都偏窄，只靠后面那一次 multiply 的 2^-40 外扩兜底。账能抵平不等于算式对。
        Interval53.Interval negativeTail = combined.low().signum() < 0
                ? new Interval53.Interval(
                        Interval53.multiply(combined.low(), DEPTH_NEGATIVE_RECIPROCAL.high()),
                        Interval53.multiply(combined.high().signum() < 0 ? combined.high() : Interval53.End.ZERO,
                                DEPTH_NEGATIVE_RECIPROCAL.low()))
                : null;
        Interval53.Interval positiveTail = combined.high().signum() > 0
                ? new Interval53.Interval(
                        Interval53.multiply(combined.low().signum() > 0 ? combined.low() : Interval53.End.ZERO,
                                DEPTH_EIGHTH.low()),
                        Interval53.multiply(combined.high(), DEPTH_EIGHTH.high()))
                : null;
        Interval53.Interval tail = negativeTail == null ? positiveTail
                : positiveTail == null ? negativeTail : negativeTail.hull(positiveTail);
        if (tail == null) {
            tail = Interval53.point(Binary1280.ZERO);
        }
        return tail.multiply(DEPTH_INTERVAL_SCALE);
    }

    /** 最终密度的区间，与 {@link #combine} 同式。 */
    Interval53.Interval combineInterval(Interval53.Interval remaining, Interval53.Interval separable,
            Interval53.Interval volatility, Interval53.Interval heightInterval, Interval53.Interval signedY) {
        return remaining.add(separable).multiply(volatility).add(heightInterval).subtract(signedY);
    }

    private static Interval53.Interval farlands$clampInterval(Interval53.Interval value, Interval53.Interval min,
            Interval53.Interval max) {
        return new Interval53.Interval(farlands$clampEnd(value.low(), min, max),
                farlands$clampEnd(value.high(), min, max));
    }

    private static Interval53.End farlands$clampEnd(Interval53.End value, Interval53.Interval min,
            Interval53.Interval max) {
        if (value.compareTo(min.low()) < 0) {
            return min.low();
        }
        return value.compareTo(max.high()) > 0 ? max.high() : value;
    }

    /**
     * 渐进会话之上的掩码入口。
     *
     * <p>
     * 证明域与 {@link #openSession} 同一处判断；掩码实现按世界配置缓存在本实例上，因为它的编译缓存与系数都只对本维度
     * 的选择成立。
     */
    @Override
    public boolean mask(Int1024 originX, Int1024 originY, Int1024 originZ, int cellWidth, int cellHeight,
            boolean[] decided, boolean[] solid) {
        ExPrecisionSectionSession session = this.openSession(originX, originY, originZ, cellWidth, cellHeight);
        return session != null && this.mask(session, originX, originY, originZ, cellWidth, cellHeight, decided, solid);
    }

    @Override
    public boolean mask(ExPrecisionSectionSession session, Int1024 originX, Int1024 originY, Int1024 originZ,
            int cellWidth, int cellHeight, boolean[] decided, boolean[] solid) {
        if (!this.certifiable || !(session instanceof ExPrecisionCwgSectionSession cwg)
                || !this.farlands$allFinite()) {
            return false;
        }
        ExPrecisionCwgMask current = this.mask;
        if (current == null) {
            synchronized (this) {
                current = this.mask;
                if (current == null) {
                    current = new ExPrecisionCwgMask(this);
                    this.mask = current;
                }
            }
        }
        return current.mask(cwg, originX, originY, originZ, cellWidth, cellHeight, decided, solid);
    }

    /**
     * 所有会被转成区间的常量是否都是有限值。
     *
     * <p>
     * 判据覆盖 13 个算子参数、两条由常量派生出来的基线，以及四路归一化常数。区间层的解码只接受有限 Binary1280，
     * 而 {@code SystemParamSpec.ofDouble} 不拒 {@code Infinity} 与 {@code NaN}，所以这道门放在这里而不是构造期：
     * 构造期抛会让那个世界直接起不来。
     */
    private boolean farlands$allFinite() {
        if (!this.height.isFinite() || !this.variation.isFinite()) {
            return false;
        }
        ExOps values = this.ops;
        return values.selectorFactor().isFinite() && values.selectorOffset().isFinite()
                && values.lowFactor().isFinite() && values.lowOffset().isFinite()
                && values.highFactor().isFinite() && values.highOffset().isFinite()
                && values.depthFactor().isFinite() && values.depthOffset().isFinite()
                && values.heightFactor().isFinite() && values.heightOffset().isFinite()
                && values.heightVariationFactor().isFinite() && values.heightVariationOffset().isFinite()
                && values.specialHeightVariationFactor().isFinite()
                && this.selector.normalization().isFinite() && this.low.normalization().isFinite()
                && this.high.normalization().isFinite() && this.depth.normalization().isFinite();
    }

    @Override
    public Binary1280 minExact() {        return BOUND.negate();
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
