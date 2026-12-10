package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import java.util.Arrays;
import com.inf.noise.util.math.fixed.SignedWords;
import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;
import love.crysh.long2.binaries.binary1280.Binary1280;

/** 按阶、X 槽和前奏组调度，同时保留各角点原有的升序累加。 */
final class ExPrecisionFlowBatch {

    private static final Binary1280 HALF = Binary1280.of(0.5);

    record Route(ExPrecisionCwgNoise noise, ExPrecisionFlowProfile[] profiles,
            ExPrecisionFlowProgressive[] known, Binary1280[] sums) {

        Route(ExPrecisionCwgNoise noise, ExPrecisionFlowProfile[] profiles, ExPrecisionFlowProgressive[] known) {
            this(noise, profiles, known, new Binary1280[profiles.length]);
            Arrays.fill(this.sums, Binary1280.ZERO);
            if (known != null) {
                for (int slot = 0; slot < known.length; slot++) {
                    if (profiles[slot] != null && known[slot] != null) {
                        this.sums[slot] = known[slot].exactPrefixSum();
                    }
                }
            }
        }

        Binary1280 normalized(int slot) {
            return this.noise.normalize(this.sums[slot].multiply(HALF));
        }

        Binary1280 knownTerm(int slot, int octave) {
            ExPrecisionFlowProgressive track = this.known == null ? null : this.known[slot];
            return track == null ? null : track.knownTerm(octave);
        }

        boolean pending(int slot, int octave) {
            return this.profiles[slot] != null && this.knownTerm(slot, octave) == null;
        }

        void add(int slot, int octave, int j, int k, ExPrecisionXLayer layer, ExPrecisionFlowNoise.Octave scratch) {
            ExPrecisionFlowProfile profile = this.profiles[slot];
            if (profile == null || this.known != null && this.known[slot] != null
                    && octave < this.known[slot].exactPrefixLength()) {
                return;
            }
            Binary1280 term = this.knownTerm(slot, octave);
            if (term == null) {
                ExPrecisionFlowNoise flow = this.noise.flow();
                Binary1280 body = layer == null ? profile.body(flow, octave, scratch)
                        : layer.body(flow, profile, octave, j, k);
                term = ExPrecisionFlowProfile.weighted(body, octave);
            }
            this.sums[slot] = this.sums[slot].add(term);
        }
    }

    static void evaluate(Route first, Route second, int sides, int rows) {
        ExPrecisionFlowNoise.Octave scalar = new ExPrecisionFlowNoise.Octave();
        SignedWords integer = new SignedWords();
        ExPrecisionFlowProfile[] pending = new ExPrecisionFlowProfile[first.profiles.length];
        int octaves = first.noise.flow().parameters().octaves();
        int stride = sides * rows;
        for (int octave = 0; octave < octaves; octave++) {
            for (int start = 0; start < pending.length; start += stride) {
                int uses = 0;
                for (int slot = start; slot < start + stride; slot++) {
                    ExPrecisionFlowProfile profile = null;
                    if (first.pending(slot, octave)) {
                        profile = first.profiles[slot];
                        uses++;
                    }
                    if (second != null && second.pending(slot, octave)) {
                        profile = second.profiles[slot];
                        uses++;
                    }
                    pending[slot] = profile;
                }
                ExPrecisionXLayer layer = ExPrecisionXLayer.prepare(pending, start, sides, rows, octave, uses, integer);
                for (int j = 0; j < rows; j++) {
                    for (int k = 0; k < sides; k++) {
                        int slot = start + j * sides + k;
                        first.add(slot, octave, j, k, layer, scalar);
                        if (second != null) {
                            second.add(slot, octave, j, k, layer, scalar);
                        }
                    }
                }
            }
        }
    }

    private ExPrecisionFlowBatch() {
    }
}
