package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;
import love.crysh.long2.binaries.binary1280.Binary1280;
import love.crysh.long2.ints.Int1024;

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

    private static final Binary1280 ZERO = Binary1280.ZERO;

    private static final Binary1280 HALF = Binary1280.of(0.5);

    private final ExPrecisionCwgNoise owner;

    private final ExPrecisionFlowNoise flow;

    private final ExPrecisionFlowProfile profile;

    /** 已揭晓阶的贡献，未揭晓为 null。 */
    private final Binary1280[] terms;

    /** 前奏的复用持有对象，第一次揭晓时建。 */
    private ExPrecisionFlowNoise.Octave scratch;

    private int revealed;

    private Binary1280 lowPrefix;

    private Binary1280 highPrefix;

    ExPrecisionFlowProgressive(ExPrecisionCwgNoise owner, Int1024 x, Int1024 y, Int1024 z) {
        this(owner, new ExPrecisionFlowProfile(owner, x, y, z));
    }

    /** 与另一路共用 profile：坐标与区间半径只构造一遍。 */
    ExPrecisionFlowProgressive(ExPrecisionCwgNoise owner, ExPrecisionFlowProfile profile) {
        this.owner = owner;
        this.flow = owner.flow();
        this.profile = profile;
        this.terms = new Binary1280[profile.octaves()];
        Binary1280 low = ZERO;
        Binary1280 high = ZERO;
        for (int k = 0; k < profile.octaves(); k++) {
            low = low.subtract(profile.bounds[k]);
            high = high.add(profile.bounds[k]);
        }
        this.lowPrefix = low;
        this.highPrefix = high;
        this.revealed = 0;
    }

    int octaves() {
        return this.profile.octaves();
    }

    /** 底层噪声，供两路成对揭晓时比较参数与共用前奏。 */
    ExPrecisionFlowNoise flow() {
        return this.flow;
    }

    /** 下一个该揭晓的阶号，没有则返回 -1。 */
    int nextOctave() {
        return this.revealed < this.profile.octaves() ? this.profile.octaves() - 1 - this.revealed : -1;
    }

    /** 某一阶的缩放后坐标，三轴。供成对揭晓时共用前奏。 */
    Binary1280[] coordinatesOf(int octave) {
        return this.profile.coordinates[octave];
    }

    boolean hasUnknown() {
        return this.revealed < this.profile.octaves();
    }

    /** 揭晓下一阶，自己算 body。 */
    void revealNext() {
        int octave = nextOctave();
        if (this.scratch == null) {
            this.scratch = new ExPrecisionFlowNoise.Octave();
        }
        reveal(octave, this.flow.octaveBodyFor(this.profile.coordinates[octave], octave, this.scratch));
    }

    /** 揭晓下一阶，body 由调用方给，用于两路共用前奏。 */
    void revealNext(Binary1280 body) {
        reveal(nextOctave(), body);
    }

    /** 补齐全部阶。 */
    void complete() {
        while (hasUnknown()) {
            revealNext();
        }
    }

    /** 当前区间，写到 {@code out[0]} 与 {@code out[1]}，都是乘二后、未减半的原始和。 */
    void prefix(Binary1280[] out) {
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
        prefix(out);
        out[0] = this.owner.normalize(out[0].multiply(HALF));
        out[1] = this.owner.normalize(out[1].multiply(HALF));
    }

    /** 补满之后的点值，供精确装配使用。补满之后区间两端相等。 */
    Binary1280 completedNormalized() {
        complete();
        Binary1280[] out = new Binary1280[2];
        normalized(out);
        return out[0];
    }

    /**
     * 只算到 profile 的长度，把已揭晓项按阶号升序重放，返回<b>乘二后</b>的值。
     *
     * <p>
     * 与 {@link #prefix} 的差别是不掺未揭晓项的界：这里已经补满，前缀的原始和就该是各项按顺序相加的结果，与
     * {@code sample} 里那个累加器逐位相同。冻结后缀的贡献由多项式另外加，两者的和再乘二分之一。
     */
    Binary1280 doubledSum() {
        complete();
        Binary1280 sum = ZERO;
        for (int octave = 0; octave < this.profile.octaves(); octave++) {
            sum = sum.add(this.terms[octave]);
        }
        return sum;
    }

    /** 落账：乘上该阶的 {@code 2^-k} 再记，然后收缩前缀。 */
    private void reveal(int octave, Binary1280 body) {
        // 与 sample 的 block * persistence 同式：persistence 逐阶乘 0.5，这里用精确的 2^-k，两者逐位相同。
        this.terms[octave] = body.multiply(Binary1280.scalb(Binary1280.ONE, -(long) octave));
        this.lowPrefix = this.lowPrefix.add(this.profile.bounds[octave]);
        this.highPrefix = this.highPrefix.subtract(this.profile.bounds[octave]);
        this.revealed++;
    }
}
