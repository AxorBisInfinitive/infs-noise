package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import com.inf.farlands.simulation.int1024.noise.Density;
import com.inf.farlands.simulation.int1024.noise.ExPrecisionMaskDensity;
import com.inf.farlands.simulation.int1024.noise.ExPrecisionRemainingBatch;
import com.inf.farlands.simulation.int1024.noise.ExPrecisionSectionDensity;
import com.inf.farlands.simulation.int1024.noise.ExPrecisionSectionSession;
import com.inf.farlands.simulation.int1024.noise.ExPrecisionSeparableDensity;
import com.inf.farlands.simulation.int1024.util.SectionBox;
import com.inf.noise.system.noise.overworld.Cwg.CwgDensity;
import com.inf.noise.util.math.dyadic.Interval53;
import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;
import love.crysh.long2.binaries.binary1280.Binary1280;
import love.crysh.long2.binaries.binary1280.Binary1280Dyadic;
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
public final class ExPrecisionCwgSimulationDensity implements ExPrecisionSeparableDensity,
        ExPrecisionSectionDensity, ExPrecisionMaskDensity, ExPrecisionRemainingBatch {

    /**
     * 一路噪声的批求值判据：是否可用，以及公共网格指数。
     *
     * <p>
     * {@code usable} 由 {@code H + 3 - q <= 1252} 推出。判据只依赖参数，所以在构造时算一次；任何一路不过，整段退回
     * 逐角点求值，不做部分降级。
     */
    record BatchPlan(boolean usable, int q) {

        static final BatchPlan UNUSABLE = new BatchPlan(false, 0);
    }

    /** selector 的判据。 */
    private final BatchPlan selectorPlan;

    /** low 的判据。 */
    private final BatchPlan lowPlan;

    /** high 的判据。 */
    private final BatchPlan highPlan;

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

    /** 批求值要求的每阶振幅乘数。批里用 {@code 2^-k} 代替逐阶乘它，只在恰为 0.5 时逐位相同。 */
    private static final Binary1280 PERSISTENCE = Binary1280.of(0.5);

    /** 批求值要求的每阶频率乘数。不是 2 时缩放坐标的网格会变细，公共网格指数的推导失效。 */
    private static final Binary1280 LACUNARITY = Binary1280.of(2.0);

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
        this.selectorPlan = farlands$planOf(selector);
        this.lowPlan = farlands$planOf(low);
        this.highPlan = farlands$planOf(high);
    }

    /**
     * 该路能否走批求值，以及它的公共网格指数。
     *
     * <p>
     * 判据链：折叠关闭、阶数在 1 到 30、{@code persistence} 为 0.5、{@code lacunarity} 为 2、三轴频率都是正的有限值、
     * 网格指数不为正，最后 {@code H + 3 - q <= 1252}。{@code H} 取 {@code 1024 + ceil(log2|f|) + (n - 1)}，那是
     * {@code |F|} 的指数上界；{@code ceil(log2|f|)} 用「网格指数加尾数位长」保守取，取大了只会让判据更严。
     *
     * <p>
     * {@code persistence} 与 {@code lacunarity} 是必要条件而不是保守项：批里用 {@code 2^-k} 代替逐阶乘
     * {@code persistence}，两者逐位相同只在它恰为 0.5 时成立；{@code lacunarity} 不是 2 时缩放坐标的网格会变细，
     * {@code q} 的推导失效。
     */
    private static BatchPlan farlands$planOf(ExPrecisionCwgNoise noise) {
        ExPrecisionFlowNoise.Parameters parameters = noise.flow().parameters();
        if (parameters.foldCoordinates()) {
            return BatchPlan.UNUSABLE;
        }
        if (parameters.octaves() < 1 || parameters.octaves() > 30) {
            return BatchPlan.UNUSABLE;
        }
        if (parameters.persistence().compareTo(PERSISTENCE) != 0
                || parameters.lacunarity().compareTo(LACUNARITY) != 0) {
            return BatchPlan.UNUSABLE;
        }
        Binary1280[] frequencies = { parameters.frequencyX(), parameters.frequencyY(), parameters.frequencyZ() };
        long grid = 0L;
        long highest = 0L;
        for (int axis = 0; axis < frequencies.length; axis++) {
            Binary1280 frequency = frequencies[axis];
            if (!frequency.isFinite() || frequency.isZero()) {
                return BatchPlan.UNUSABLE;
            }
            long quantum = frequency.scaleExponent();
            long ceiling = quantum + farlands$bitLengthOf(frequency);
            long extent = 1024L + ceiling + (parameters.octaves() - 1L);
            if (axis == 0 || quantum < grid) {
                grid = quantum;
            }
            if (axis == 0 || extent > highest) {
                highest = extent;
            }
        }
        if (grid > 0L) {
            return BatchPlan.UNUSABLE;
        }
        if (highest + 3L - grid > 1252L) {
            return BatchPlan.UNUSABLE;
        }
        return new BatchPlan(true, (int) grid);
    }

    /** 该值的幅值位长。 */
    private static long farlands$bitLengthOf(Binary1280 value) {
        long[] magnitude = Binary1280Dyadic.magnitude(value);
        for (int index = magnitude.length - 1; index >= 0; index--) {
            if (magnitude[index] != 0L) {
                return (long) index * 64L + (64L - Long.numberOfLeadingZeros(magnitude[index]));
            }
        }
        return 0L;
    }

    /** selector 的批求值判据。 */
    BatchPlan selectorPlan() {
        return this.selectorPlan;
    }

    /** low 的批求值判据。 */
    BatchPlan lowPlan() {
        return this.lowPlan;
    }

    /** high 的批求值判据。 */
    BatchPlan highPlan() {
        return this.highPlan;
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
     * selector 落在端点时只算选中的一路；内区且 low 与 high 参数一致时才成对求值。
     */
    @Override
    public Binary1280 computeRemaining(Int1024 x, Int1024 y, Int1024 z) {
        Binary1280 selectorValue = this.selectorOf(this.selector.normalized(x, y, z));
        switch (this.branch(selectorValue)) {
            case LOW:
                return this.lowOf(this.normalizedSide(this.low, x, y, z));
            case HIGH:
                return this.highOf(this.normalizedSide(this.high, x, y, z));
            default:
                break;
        }
        if (this.sharePrelude) {
            Binary1280[] pair = ExPrecisionFlowNoise.sampleShared(this.low.flow(), this.high.flow(), x, y, z);
            return this.mix(selectorValue, this.low.normalize(pair[0]), this.high.normalize(pair[1]));
        }
        return this.mix(selectorValue, this.low.normalized(x, y, z), this.high.normalized(x, y, z));
    }

    /** selector 落点决定的三个分支。 */
    enum Branch {

        /** selector 钳到 0，只剩 low。 */
        LOW,

        /** selector 钳到 1，只剩 high。 */
        HIGH,

        /** 落在内区，两路都要。 */
        INTERIOR
    }

    /**
     * 三分支的判据。
     *
     * <p>
     * 单点求值与批求值共用这一处。两处各写一份比较也能对，但边界相等的那种输入迟早会在其中一处写反，症状是一整段
     * 材料的正负互换。
     */
    Branch branch(Binary1280 clampedSelector) {
        if (clampedSelector.compareTo(Binary1280.ZERO) <= 0) {
            return Branch.LOW;
        }
        return clampedSelector.compareTo(Binary1280.ONE) >= 0 ? Branch.HIGH : Branch.INTERIOR;
    }

    private Binary1280 normalizedSide(ExPrecisionCwgNoise side, Int1024 x, Int1024 y, Int1024 z) {
        if (this.sharePrelude) {
            return side.normalize(side.flow().sampleWithVerticalPrelude(x, y, z));
        }
        return side.normalized(x, y, z);
    }

    /**
     * 按已钳制的 selector 合成 remaining。
     *
     * <p>
     * 批求值先把三路归一化值算好，再从这里收口；单点求值经 {@link #remainingOf(NormalizedSource,
     * NormalizedSource, NormalizedSource)} 转到同一处。{@code clampedSelector} 同时是分支判据与内区混合的位置参数。
     */
    Binary1280 remainingOf(Binary1280 clampedSelector, NormalizedSource low, NormalizedSource high) {
        switch (this.branch(clampedSelector)) {
            case LOW:
                return this.lowOf(low.normalized());
            case HIGH:
                return this.highOf(high.normalized());
            default:
                return this.mix(clampedSelector, low.normalized(), high.normalized());
        }
    }

    Binary1280 remainingOf(NormalizedSource selector, NormalizedSource low, NormalizedSource high) {
        return this.remainingOf(this.selectorOf(selector.normalized()), low, high);
    }

    /**
     * 一段的全部 remaining，走 X 层乘积复用。
     *
     * <p>
     * 只在三路判据都通过时接管，否则返回 {@code null} 让采样器走逐角点求值。返回值的槽位与采样器同一套：
     * {@code (i * cornersY + j) * cornersZ + k}。
     */
    @Override
    public Binary1280[] remainingBatch(SectionBox box, int cellWidth, int cellHeight) {
        if (!this.selectorPlan.usable() || !this.lowPlan.usable() || !this.highPlan.usable()) {
            return null;
        }
        return new ExPrecisionCwgRemainingBatch(this, box, cellWidth, cellHeight).run();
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

    /** 除 depth 项以外的区间，分支顺序与 {@link #remainingOf} 一致。 */
    Interval53.Interval remainingInterval(Interval53.Interval selector, Interval53.Interval low,
            Interval53.Interval high) {
        Interval53.Interval selectorValue = farlands$clampInterval(
                selector.multiply(Interval53.spanOf(this.ops.selectorFactor()))
                        .add(Interval53.spanOf(this.ops.selectorOffset())),
                ZERO_INTERVAL, ONE_INTERVAL);
        Interval53.Interval lowValue = low.multiply(Interval53.spanOf(this.ops.lowFactor()))
                .add(Interval53.spanOf(this.ops.lowOffset()));
        Interval53.Interval highValue = high.multiply(Interval53.spanOf(this.ops.highFactor()))
                .add(Interval53.spanOf(this.ops.highOffset()));
        if (selectorValue.high().signum() <= 0) {
            return lowValue;
        }
        if (selectorValue.low().compareTo(ONE_INTERVAL.low()) >= 0) {
            return highValue;
        }
        Interval53.Interval mixed = lowValue.add(selectorValue.multiply(highValue.subtract(lowValue)));
        if (selectorValue.low().signum() <= 0) {
            mixed = mixed.hull(lowValue);
        }
        if (selectorValue.high().compareTo(ONE_INTERVAL.low()) >= 0) {
            mixed = mixed.hull(highValue);
        }
        return mixed;
    }

    /** depth 项的区间：按零分两支、钳制、分段尾部，与 {@link #separableOf} 同序。 */
    Interval53.Interval separableInterval(Interval53.Interval normalizedDepth) {
        Interval53.Interval value = normalizedDepth.multiply(Interval53.spanOf(this.ops.depthFactor()))
                .add(Interval53.spanOf(this.ops.depthOffset()));
        Interval53.End low = value.low();
        Interval53.End high = value.high();
        Interval53.Interval negative = null;
        Interval53.Interval positive = null;
        if (low.signum() <= 0) {
            Interval53.End upper = high.signum() <= 0 ? high : Interval53.End.ZERO;
            Interval53.End factor = Interval53.spanOf(NEGATIVE_THREE_TENTHS).low();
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
                combined.multiply(Interval53.spanOf(THREE)).subtract(Interval53.point(2L)), NEGATIVE_TWO_INTERVAL,
                ONE_INTERVAL);
        // 尾部对有序端点单调：负支乘 1/5.6，正支乘 1/8，零不动，再乘 DEPTH_SCALE。
        Interval53.Interval negativeTail = combined.low().signum() < 0
                ? new Interval53.Interval(
                        Interval53.multiply(combined.low(), Interval53.spanOf(NEGATIVE_DEPTH_RECIPROCAL).low()),
                        Interval53.multiply(combined.high().signum() < 0 ? combined.high() : Interval53.End.ZERO,
                                Interval53.spanOf(NEGATIVE_DEPTH_RECIPROCAL).high()))
                : null;
        Interval53.Interval positiveTail = combined.high().signum() > 0
                ? new Interval53.Interval(
                        Interval53.multiply(combined.low().signum() > 0 ? combined.low() : Interval53.End.ZERO,
                                Interval53.spanOf(EIGHTH).low()),
                        Interval53.multiply(combined.high(), Interval53.spanOf(EIGHTH).high()))
                : null;
        Interval53.Interval tail = negativeTail == null ? positiveTail
                : positiveTail == null ? negativeTail : negativeTail.hull(positiveTail);
        if (tail == null) {
            tail = Interval53.point(Binary1280.ZERO);
        }
        return tail.multiply(Interval53.spanOf(DEPTH_SCALE));
    }

    /** 最终密度的区间，与 {@link #combine} 同式：两对角各算一次再取包。 */
    Interval53.Interval combineInterval(Interval53.Interval remaining, Interval53.Interval separable, Int1024 y) {
        Binary1280 yExact = Binary1280.of(y);
        Binary1280 volatility = farlands$volatility(yExact);
        Binary1280 sign = farlands$signum(volatility);
        Interval53.Interval scaled = remaining.add(separable).multiply(Interval53.spanOf(volatility))
                .add(Interval53.spanOf(this.height));
        return scaled.subtract(Interval53.spanOf(sign.multiply(yExact)));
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
        if (!farlands$inProofDomain(this.selector) || !farlands$inProofDomain(this.low)
                || !farlands$inProofDomain(this.high) || !farlands$inProofDomain(this.depth)) {
            return false;
        }
        // 参数由用户填，界面上不校验有限性。非有限项会让区间的解码抛出，所以整段退回会话路径。
        if (!this.farlands$allFinite()) {
            return false;
        }
        ExPrecisionCwgMask current = this.mask;
        if (current == null) {
            current = new ExPrecisionCwgMask(this);
            this.mask = current;
        }
        return current.mask(originX, originY, originZ, cellWidth, cellHeight, decided, solid);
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
