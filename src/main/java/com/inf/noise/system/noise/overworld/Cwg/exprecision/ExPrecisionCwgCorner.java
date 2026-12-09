package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;
import love.crysh.long2.binaries.binary1280.Binary1280;
import love.crysh.long2.ints.Int1024;

/**
 * 一个角点的证书状态：selector、low、high 三路渐进，加一路按 XZ 共享的 depth。
 *
 * <p>
 * 区间按源码的算子顺序传播：加法同向、减法交叉、乘法取四积极值、已知符号的常数按端点；钳制按端点，逐段单调的尾部也按
 * 端点。selector 先被钳到 {@code [0, 1]}，落在两个端点时只算需要的那一条，落在内区时按 {@code L + S * (H - L)} 求
 * 包络，再把两个端点分支的值一并 hull 进来，覆盖源码在三处的分支差异。
 *
 * <p>
 * 三处分配上的处理：low 与 high 在频率阶数全同时共用一份 {@link ExPrecisionFlowProfile}；内区同时揭晓两路时共用一次
 * 前奏；{@link #exact} 用已揭晓的项补齐后走密度的唯一一份混合算式，不重新跑整条链。
 */
final class ExPrecisionCwgCorner {

    private static final Binary1280 ZERO = Binary1280.ZERO;

    private static final Binary1280 ONE = Binary1280.ONE;

    private static final Binary1280 THREE = Binary1280.of(3.0);

    private static final Binary1280 TWO = Binary1280.of(2.0);

    private static final Binary1280 NEGATIVE_TWO = Binary1280.of(-2.0);

    private static final Binary1280 NEGATIVE_THREE_TENTHS = Binary1280.of(-0.3);

    private static final int UNKNOWN = 0;

    private static final int LOW = 1;

    private static final int HIGH = 2;

    private final ExPrecisionCwgSimulationDensity density;

    private final Int1024 x;

    private final Int1024 y;

    private final Int1024 z;

    private final ExPrecisionFlowProgressive selector;

    private final ExPrecisionFlowProgressive low;

    private final ExPrecisionFlowProgressive high;

    private final ExPrecisionFlowProgressive depth;

    /** low 与 high 的参数只差种子时，两路可以共用前奏。 */
    private final boolean sharePrelude;

    private int branch;

    private boolean depthResolved;

    private Binary1280 depthValue;

    private Binary1280 exactValue;

    /** 成对揭晓时的前奏持有对象。 */
    private ExPrecisionFlowNoise.Octave pairScratch;

    private final Binary1280[] selectorRange = new Binary1280[2];

    private final Binary1280[] lowRange = new Binary1280[2];

    private final Binary1280[] highRange = new Binary1280[2];

    private final Binary1280[] remaining = new Binary1280[2];

    private final Binary1280[] depthRange = new Binary1280[2];

    private final Binary1280[] scratch = new Binary1280[2];

    ExPrecisionCwgCorner(ExPrecisionCwgSimulationDensity density, Int1024 x, Int1024 y, Int1024 z,
            ExPrecisionFlowProgressive depth) {
        this.density = density;
        this.x = x;
        this.y = y;
        this.z = z;
        this.depth = depth;
        this.selector = new ExPrecisionFlowProgressive(density.selectorNoise(), x, y, z);
        this.sharePrelude = density.lowNoise().flow().sharesPreludeWith(density.highNoise().flow());
        if (this.sharePrelude) {
            ExPrecisionFlowProfile profile = new ExPrecisionFlowProfile(density.lowNoise(), x, y, z);
            this.low = new ExPrecisionFlowProgressive(density.lowNoise(), profile);
            this.high = new ExPrecisionFlowProgressive(density.highNoise(), profile);
        } else {
            this.low = new ExPrecisionFlowProgressive(density.lowNoise(), x, y, z);
            this.high = new ExPrecisionFlowProgressive(density.highNoise(), x, y, z);
        }
        this.branch = UNKNOWN;
    }

    /** 当前区间的上下界，写到 {@code out}。返回假表示给不出可用区间。 */
    boolean bounds(Binary1280[] out) {
        Binary1280[] remainingRange = this.remainingBounds();
        Binary1280[] depthBounds = this.depthBounds();
        Binary1280 atLow = this.density.combine(remainingRange[0], depthBounds[0], this.y);
        Binary1280 atHigh = this.density.combine(remainingRange[1], depthBounds[1], this.y);
        if (!atLow.isFinite() || !atHigh.isFinite()) {
            return false;
        }
        if (atLow.compareTo(atHigh) <= 0) {
            out[0] = atLow;
            out[1] = atHigh;
        } else {
            out[0] = atHigh;
            out[1] = atLow;
        }
        return true;
    }

    /** 推进一轮。返回假表示已经推无可推。 */
    boolean advance() {
        boolean progress = false;
        if (this.branch == UNKNOWN) {
            if (this.selector.hasUnknown()) {
                this.selector.revealNext();
                progress = true;
            }
            this.remainingBounds();
        }
        if (this.branch == LOW) {
            if (this.low.hasUnknown()) {
                this.low.revealNext();
                progress = true;
            }
        } else if (this.branch == HIGH) {
            if (this.high.hasUnknown()) {
                this.high.revealNext();
                progress = true;
            }
        } else if (this.low.hasUnknown() || this.high.hasUnknown()) {
            int lowOctave = this.low.nextOctave();
            int highOctave = this.high.nextOctave();
            if (this.sharePrelude && lowOctave >= 0 && lowOctave == highOctave) {
                // 两路同一阶，前奏只算一次。
                if (this.pairScratch == null) {
                    this.pairScratch = new ExPrecisionFlowNoise.Octave();
                }
                Binary1280[] pair = ExPrecisionFlowNoise.octaveBodiesFor(this.low.flow(), this.high.flow(),
                        this.low.coordinatesOf(lowOctave), lowOctave, this.pairScratch);
                this.low.revealNext(pair[0]);
                this.high.revealNext(pair[1]);
                progress = true;
            } else {
                if (this.low.hasUnknown()) {
                    this.low.revealNext();
                    progress = true;
                }
                if (this.high.hasUnknown()) {
                    this.high.revealNext();
                    progress = true;
                }
            }
        }
        if (!this.depthResolved && this.depth.hasUnknown()) {
            this.depth.revealNext();
            this.depthBounds();
            progress = true;
        }
        return progress;
    }

    /**
     * 精确值，按角点缓存。
     *
     * <p>
     * 三路补齐之后走密度里唯一一份混合算式与唯一一份 depth 变换，所以与 {@code computeExact} 逐位相同是结构性质：
     * 同一份代码、同一串运算顺序，只是入参的来源不同。补齐过程中已揭晓的阶不重算。
     *
     * <p>
     * depth 那一路必须过 {@code separableOf}。它的产出是变换后的项，{@code combine} 要的就是那个；直接传原始归一化
     * 噪声会静默跳过因子、分支与钳制。
     */
    Binary1280 exact() {
        if (this.exactValue == null) {
            this.exactValue = this.density.combine(
                    this.density.remainingOf(this.selector::completedNormalized,
                            this.low::completedNormalized, this.high::completedNormalized),
                    this.density.separableOf(this.depth.completedNormalized()), this.y);
        }
        return this.exactValue;
    }

    /** 除 depth 项以外的区间，顺带把 selector 的分支定下来。 */
    private Binary1280[] remainingBounds() {
        farlands$value(this.selector, this.density.ops().selectorFactor(),
                this.density.ops().selectorOffset(), this.selectorRange);
        Binary1280 selectorLow = farlands$clamp(this.selectorRange[0], ZERO, ONE);
        Binary1280 selectorHigh = farlands$clamp(this.selectorRange[1], ZERO, ONE);
        if (selectorHigh.compareTo(ZERO) <= 0) {
            this.branch = LOW;
            farlands$value(this.low, this.density.ops().lowFactor(), this.density.ops().lowOffset(),
                    this.lowRange);
            this.remaining[0] = this.lowRange[0];
            this.remaining[1] = this.lowRange[1];
            return this.remaining;
        }
        if (selectorLow.compareTo(ONE) >= 0) {
            this.branch = HIGH;
            farlands$value(this.high, this.density.ops().highFactor(), this.density.ops().highOffset(),
                    this.highRange);
            this.remaining[0] = this.highRange[0];
            this.remaining[1] = this.highRange[1];
            return this.remaining;
        }
        this.branch = UNKNOWN;
        farlands$value(this.low, this.density.ops().lowFactor(), this.density.ops().lowOffset(), this.lowRange);
        farlands$value(this.high, this.density.ops().highFactor(), this.density.ops().highOffset(),
                this.highRange);
        Binary1280 deltaLow = this.highRange[0].subtract(this.lowRange[1]);
        Binary1280 deltaHigh = this.highRange[1].subtract(this.lowRange[0]);
        farlands$multiply(selectorLow, selectorHigh, deltaLow, deltaHigh, this.scratch);
        Binary1280 resultLow = this.lowRange[0].add(this.scratch[0]);
        Binary1280 resultHigh = this.lowRange[1].add(this.scratch[1]);
        // 端点分支与内区求法在最后一两个 ulp 上可能不同，两端各 hull 一次把源码的分支差异也盖住。
        if (selectorLow.compareTo(ZERO) <= 0) {
            resultLow = farlands$min(resultLow, this.lowRange[0]);
            resultHigh = farlands$max(resultHigh, this.lowRange[1]);
        }
        if (selectorHigh.compareTo(ONE) >= 0) {
            resultLow = farlands$min(resultLow, this.highRange[0]);
            resultHigh = farlands$max(resultHigh, this.highRange[1]);
        }
        this.remaining[0] = resultLow;
        this.remaining[1] = resultHigh;
        return this.remaining;
    }

    /** depth 项的区间；平台一经证实就固定成常量。 */
    private Binary1280[] depthBounds() {
        if (this.depthResolved) {
            this.depthRange[0] = this.depthValue;
            this.depthRange[1] = this.depthValue;
            return this.depthRange;
        }
        farlands$value(this.depth, this.density.ops().depthFactor(), this.density.ops().depthOffset(),
                this.depthRange);
        Binary1280 low = this.depthRange[0];
        Binary1280 high = this.depthRange[1];
        Binary1280 negativeLow = null;
        Binary1280 negativeHigh = null;
        Binary1280 positiveLow = null;
        Binary1280 positiveHigh = null;
        if (low.compareTo(ZERO) <= 0) {
            Binary1280 upper = high.compareTo(ZERO) <= 0 ? high : ZERO;
            // 乘负常数会翻转端点：区间上端给下界。
            negativeLow = upper.multiply(NEGATIVE_THREE_TENTHS);
            negativeHigh = low.multiply(NEGATIVE_THREE_TENTHS);
        }
        if (high.compareTo(ZERO) >= 0) {
            positiveLow = low.compareTo(ZERO) >= 0 ? low : ZERO;
            positiveHigh = high;
        }
        Binary1280 combinedLow = negativeLow == null ? positiveLow
                : positiveLow == null ? negativeLow : farlands$min(negativeLow, positiveLow);
        Binary1280 combinedHigh = negativeHigh == null ? positiveHigh
                : positiveHigh == null ? negativeHigh : farlands$max(negativeHigh, positiveHigh);
        combinedLow = farlands$clamp(combinedLow.multiply(THREE).subtract(TWO), NEGATIVE_TWO, ONE);
        combinedHigh = farlands$clamp(combinedHigh.multiply(THREE).subtract(TWO), NEGATIVE_TWO, ONE);
        if (combinedLow.compareTo(combinedHigh) > 0) {
            Binary1280 swap = combinedLow;
            combinedLow = combinedHigh;
            combinedHigh = swap;
        }
        if (combinedLow.compareTo(combinedHigh) == 0
                && (combinedLow.compareTo(NEGATIVE_TWO) == 0 || combinedLow.compareTo(ONE) == 0)) {
            this.depthResolved = true;
            this.depthValue = this.density.depthTail(combinedLow);
            this.depthRange[0] = this.depthValue;
            this.depthRange[1] = this.depthValue;
            return this.depthRange;
        }
        Binary1280 tailLow = this.density.depthTail(combinedLow);
        Binary1280 tailHigh = this.density.depthTail(combinedHigh);
        this.depthRange[0] = farlands$min(tailLow, tailHigh);
        this.depthRange[1] = farlands$max(tailLow, tailHigh);
        return this.depthRange;
    }

    /** 一路噪声的取值区间：归一化后乘因子加偏移。因子为负翻转端点，为零给常数。 */
    private static void farlands$value(ExPrecisionFlowProgressive track, Binary1280 factor, Binary1280 offset,
            Binary1280[] out) {
        track.normalized(out);
        int sign = factor.compareTo(ZERO);
        Binary1280 low;
        Binary1280 high;
        if (sign == 0) {
            low = ZERO;
            high = ZERO;
        } else if (sign > 0) {
            low = out[0].multiply(factor);
            high = out[1].multiply(factor);
        } else {
            low = out[1].multiply(factor);
            high = out[0].multiply(factor);
        }
        out[0] = low.add(offset);
        out[1] = high.add(offset);
    }

    private static void farlands$multiply(Binary1280 aLow, Binary1280 aHigh, Binary1280 bLow, Binary1280 bHigh,
            Binary1280[] out) {
        Binary1280 p0 = aLow.multiply(bLow);
        Binary1280 p1 = aLow.multiply(bHigh);
        Binary1280 p2 = aHigh.multiply(bLow);
        Binary1280 p3 = aHigh.multiply(bHigh);
        out[0] = farlands$min(farlands$min(p0, p1), farlands$min(p2, p3));
        out[1] = farlands$max(farlands$max(p0, p1), farlands$max(p2, p3));
    }

    private static Binary1280 farlands$min(Binary1280 a, Binary1280 b) {
        return a.compareTo(b) <= 0 ? a : b;
    }

    private static Binary1280 farlands$max(Binary1280 a, Binary1280 b) {
        return a.compareTo(b) >= 0 ? a : b;
    }

    private static Binary1280 farlands$clamp(Binary1280 value, Binary1280 min, Binary1280 max) {
        if (value.compareTo(min) < 0) {
            return min;
        }
        return value.compareTo(max) > 0 ? max : value;
    }
}
