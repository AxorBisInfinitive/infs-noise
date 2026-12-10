package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;
import love.crysh.long2.binaries.binary1280.Binary1280;

/**
 * 一路噪声的渐进状态：按阶给出未揭晓项的区间，从最高阶往下揭晓。
 *
 * <p>
 * 每阶的贡献是 {@code T[k] = body[k] * 2^-k}，其中 {@code body} 是源码乘二后的 coherent 结果。累加前必须乘
 * {@code 2^-k}，与 {@code sample} 里的 {@code block * persistence} 同式；收尾的 {@code *0.5} 在
 * {@link #normalized} 里做一次，也在同一处。
 *
 * <p>
 * 未揭晓项的区间是 {@code [-Q[k], Q[k]]}，{@code Q} 由 {@link ExPrecisionFlowProfile} 给出。揭晓严格从最高阶往低阶
 * 连续进行，所以未揭晓前缀只有一个边界：{@code lowPrefix}/{@code highPrefix} 是边界以下全部 {@code -Q} 与全部
 * {@code +Q} 的和。已揭晓项按阶号升序回放，与 {@code sample} 的累加顺序一致。
 */
final class ExPrecisionFlowProgressive {

    private static final Binary1280 HALF = Binary1280.of(0.5);

    private final ExPrecisionCwgNoise owner;

    private final ExPrecisionFlowNoise flow;

    private final ExPrecisionFlowProfile profile;

    /** 已揭晓阶的贡献，未揭晓为 null。 */
    private Binary1280[] terms;

    private Binary1280[] bounds;

    /** 前奏的复用持有对象，第一次揭晓时建。 */
    private ExPrecisionFlowNoise.Octave scratch;

    private int revealed;

    private Binary1280 lowPrefix;

    private Binary1280 highPrefix;

    private Binary1280 exactNormalized;
    private Binary1280 exactSeparable;
    private Binary1280 exactPrefixSum = Binary1280.ZERO;
    private int exactPrefixLength;

    /** 与另一路共用 profile：坐标与区间半径只构造一遍。 */
    ExPrecisionFlowProgressive(ExPrecisionCwgNoise owner, ExPrecisionFlowProfile profile) {
        this.owner = owner;
        this.flow = owner.flow();
        this.profile = profile;
    }

    private void initializeBounds() {
        if (this.bounds == null) {
            this.ensureTerms();
            ExPrecisionFlowProfile.SessionBounds initial = this.profile.sessionBounds();
            this.bounds = initial.radii();
            this.lowPrefix = initial.low();
            this.highPrefix = initial.high();
        }
    }

    Binary1280 knownTerm(int octave) {
        return this.terms == null ? null : this.terms[octave];
    }

    private void ensureTerms() {
        if (this.terms == null) {
            this.terms = new Binary1280[this.profile.octaves()];
        }
    }

    Binary1280 exactPrefix(int stop) {
        if (stop == 0) {
            return Binary1280.ZERO;
        }
        this.ensureTerms();
        boolean extend = stop >= this.exactPrefixLength;
        Binary1280 sum = extend ? this.exactPrefixSum : Binary1280.ZERO;
        int start = extend ? this.exactPrefixLength : 0;
        for (int octave = start; octave < stop; octave++) {
            Binary1280 term = this.terms[octave];
            if (term == null) {
                term = ExPrecisionFlowProfile.weighted(this.profile.body(this.flow, octave, scratch()), octave);
                this.terms[octave] = term;
            }
            sum = sum.add(term);
        }
        if (extend) {
            this.exactPrefixSum = sum;
            this.exactPrefixLength = stop;
        }
        return sum;
    }

    Binary1280 exactPrefixSum() {
        return this.exactPrefixSum;
    }

    int exactPrefixLength() {
        return this.exactPrefixLength;
    }

    void complete(Binary1280 doubledSum) {
        this.exactNormalized = this.owner.normalize(doubledSum.multiply(HALF));
    }

    Binary1280 completedSeparable(ExPrecisionCwgSimulationDensity density) {
        if (this.exactSeparable == null) {
            this.exactSeparable = density.separableOf(this.completedNormalized());
        }
        return this.exactSeparable;
    }

    /** 下一个该揭晓的阶号，没有则返回 -1。 */
    int nextOctave() {
        return this.hasUnknown() ? this.profile.octaves() - 1 - this.revealed : -1;
    }

    Binary1280[] pairedBodies(ExPrecisionFlowProgressive other, int octave, ExPrecisionFlowNoise.Octave scratch) {
        return this.profile.bodies(this.flow, other.flow, octave, scratch);
    }

    boolean hasUnknown() {
        return this.exactNormalized == null && this.revealed < this.profile.octaves();
    }

    /** 揭晓下一阶，自己算 body。 */
    void revealNext() {
        int octave = nextOctave();
        Binary1280 known = this.knownTerm(octave);
        reveal(octave, known != null ? known
                : ExPrecisionFlowProfile.weighted(this.profile.body(this.flow, octave, scratch()), octave));
    }

    /** 揭晓下一阶，body 由调用方给，用于两路共用前奏。 */
    void revealNext(Binary1280 body) {
        int octave = nextOctave();
        reveal(octave, ExPrecisionFlowProfile.weighted(body, octave));
    }

    private ExPrecisionFlowNoise.Octave scratch() {
        if (this.scratch == null) {
            this.scratch = new ExPrecisionFlowNoise.Octave();
        }
        return this.scratch;
    }

    /** 当前区间，写到 {@code out[0]} 与 {@code out[1]}，都是乘二后、未减半的原始和。 */
    private void prefix(Binary1280[] out) {
        this.initializeBounds();
        Binary1280 low = this.lowPrefix;
        Binary1280 high = this.highPrefix;
        for (int octave = this.profile.octaves() - this.revealed; octave < this.profile.octaves(); octave++) {
            low = low.add(this.terms[octave]);
            high = high.add(this.terms[octave]);
        }
        out[0] = low;
        out[1] = high;
    }

    /**
     * 归一化后的区间。归一化是 {@code 0.5 * sum * normalization - 1}，前一步的减半与 {@code sample} 的收尾同一句，
     * 乘数为正，逐端点映射即可。
     */
    void normalized(Binary1280[] out) {
        if (this.exactNormalized != null) {
            out[0] = this.exactNormalized;
            out[1] = this.exactNormalized;
            return;
        }
        prefix(out);
        out[0] = this.owner.normalize(out[0].multiply(HALF));
        out[1] = this.owner.normalize(out[1].multiply(HALF));
    }

    /**
     * 按原参考顺序从 +0 累加，已揭晓的高阶项直接复用。
     *
     * <p>会话只接受有限 double 频率、逐阶倍频和至多 30 阶。若某轴在第零阶之后才越过 int32，首次越界时
     * 缩放后坐标的绝对值小于 2^32，坐标和频率的位长上界最多再放宽两位，所以该轴的 log2D 此时至多为 34。
     * 已越界的轴每阶的 log2D 至多增加一。于是各轴全程增长至多 63，半径的二次幂指数跨度至多
     * 3 * (2 + 3 * 63) + 63 + 29 = 665。至多 30 个半径的和及逐项撤销都可精确表示；
     * 原区间完成时，两个累加器都恰好归零。
     */
    Binary1280 completedNormalized() {
        if (this.exactNormalized == null) {
            Binary1280 sum = this.exactPrefixSum;
            for (int octave = this.exactPrefixLength; octave < this.profile.octaves(); octave++) {
                Binary1280 term = this.knownTerm(octave);
                if (term == null) {
                    term = ExPrecisionFlowProfile.weighted(this.profile.body(this.flow, octave, scratch()), octave);
                }
                sum = sum.add(term);
            }
            this.complete(sum);
        }
        return this.exactNormalized;
    }

    /** 落账：乘上该阶的 {@code 2^-k} 再记，然后收缩前缀。 */
    private void reveal(int octave, Binary1280 term) {
        this.initializeBounds();
        this.terms[octave] = term;
        this.lowPrefix = this.lowPrefix.add(this.bounds[octave]);
        this.highPrefix = this.highPrefix.subtract(this.bounds[octave]);
        this.revealed++;
    }
}
