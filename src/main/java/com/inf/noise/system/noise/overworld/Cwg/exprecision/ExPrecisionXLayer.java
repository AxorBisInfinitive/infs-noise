package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import java.util.Arrays;
import com.inf.noise.util.math.fixed.SignedWords;
import com.inf.noise.util.math.fixed.SignedWords.Dyadic;
import com.inf.noise.util.math.fixed.SignedWords.Value;
import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;
import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise.AxisSample;
import love.crysh.long2.binaries.binary1280.Binary1280;

/** 当前八度与 X 槽的未舍入轴乘积。 */
final class ExPrecisionXLayer {

    private static final int PRECISION = Binary1280.FORMAT.precision();

    private final AxisSample x;
    private final Products complement;
    private final Products weight;
    private final boolean complementNegative;
    private final boolean weightNegative;
    private final int zStart;

    private ExPrecisionXLayer(AxisSample x, Products complement, Products weight, boolean complementNegative,
            boolean weightNegative, int zStart) {
        this.x = x;
        this.complement = complement;
        this.weight = weight;
        this.complementNegative = complementNegative;
        this.weightNegative = weightNegative;
        this.zStart = zStart;
    }

    static ExPrecisionXLayer prepare(ExPrecisionFlowProfile[] profiles, int offset, int sides, int rows,
            int octave, int uses, SignedWords scratch) {
        if (uses < 4) {
            return null;
        }
        ExPrecisionFlowProfile first = null;
        for (int slot = offset; slot < offset + sides * rows && first == null; slot++) {
            first = profiles[slot];
        }
        if (first == null) {
            return null;
        }
        AxisSample x = first.xSample(octave);
        if (x.weight().isZero() || x.complement().isZero()
                || !x.weight().isFinite() || !x.complement().isFinite()) {
            return null;
        }
        Dyadic w = Dyadic.of(x.weight());
        Dyadic c = Dyadic.of(x.complement());
        if (Math.max(c.value().bits(), w.value().bits()) <= Long.SIZE) {
            return null;
        }
        // 轴位置与权重无关，每个活跃坐标只解码一次。解析 Binary1280 的实际位权也覆盖折叠坐标。
        Dyadic[] axes = new Dyadic[1 + rows + sides];
        Binary1280 scaledX = first.xCoordinate(octave);
        if (!scaledX.isFinite()) {
            return null;
        }
        axes[0] = Dyadic.of(scaledX);
        for (int j = 0; j < rows; j++) {
            for (int k = 0; k < sides; k++) {
                ExPrecisionFlowProfile profile = profiles[offset + j * sides + k];
                if (profile == null) {
                    continue;
                }
                int ySlot = 1 + j;
                int zSlot = 1 + rows + k;
                if (axes[ySlot] == null) {
                    Binary1280 y = profile.yCoordinate(octave);
                    if (!y.isFinite()) {
                        return null;
                    }
                    axes[ySlot] = Dyadic.of(y);
                }
                if (axes[zSlot] == null) {
                    Binary1280 z = profile.zCoordinate(octave);
                    if (!z.isFinite()) {
                        return null;
                    }
                    axes[zSlot] = Dyadic.of(z);
                }
            }
        }
        long grid = 0L;
        long height = 31L;
        int largestCoordinate = 0;
        for (Dyadic axis : axes) {
            if (axis == null || axis.value().bits() == 0) {
                continue;
            }
            int bits = axis.value().bits();
            grid = Math.min(grid, axis.exponent());
            height = Math.max(height, axis.exponent() + bits);
            largestCoordinate = Math.max(largestCoordinate, bits);
        }
        long gradientBits = height + 3L - grid;
        int weightBits = Math.max(c.value().bits(), w.value().bits());
        // B 位同时覆盖任意梯度部分和，以及构造时绝对值最大的各轴、格点项的和。
        if (gradientBits > PRECISION || gradientBits + weightBits + 1L > SignedWords.CAPACITY_BITS
                || largestCoordinate <= Long.SIZE) {
            return null;
        }
        Value[] coordinates = new Value[axes.length];
        for (int i = 0; i < axes.length; i++) {
            if (axes[i] != null) {
                coordinates[i] = axes[i].onGrid(grid);
            }
        }
        Products left = new Products(c, grid, coordinates, scratch);
        Products right = c.exponent() == w.exponent() && Arrays.equals(c.value().words(), w.value().words())
                ? left : new Products(w, grid, coordinates, scratch);
        return new ExPrecisionXLayer(x, left, right, c.value().negative(), w.value().negative(), 1 + rows);
    }

    Binary1280 body(ExPrecisionFlowNoise flow, ExPrecisionFlowProfile profile, int octave, int j, int k) {
        AxisSample y = profile.ySample(octave);
        AxisSample z = profile.zSample(octave);
        int seed = flow.parameters().seed() + octave;
        int yLo = y == null ? 0 : y.lo();
        int yHi = y == null ? 0 : y.hi();
        int ySlot = y == null ? -1 : 1 + j;
        int zSlot = this.zStart + k;
        Binary1280 x00 = edge(flow, seed, yLo, z.lo(), ySlot, zSlot, 0, 0);
        Binary1280 x10 = y == null ? null : edge(flow, seed, yHi, z.lo(), ySlot, zSlot, 1, 0);
        Binary1280 x01 = edge(flow, seed, yLo, z.hi(), ySlot, zSlot, 0, 1);
        Binary1280 x11 = y == null ? null : edge(flow, seed, yHi, z.hi(), ySlot, zSlot, 1, 1);
        return flow.finishXLayer(x00, x10, x01, x11, y, z);
    }

    private Binary1280 edge(ExPrecisionFlowNoise flow, int seed, int y, int z, int ySlot, int zSlot,
            int ySide, int zSide) {
        Binary1280 a = this.complement.gradient(flow.packedGradient(seed, this.x.lo(), y, z),
                this.x.lo(), y, z, 0, ySlot, zSlot, ySide, zSide, this.complementNegative);
        Binary1280 b = this.weight.gradient(flow.packedGradient(seed, this.x.hi(), y, z),
                this.x.hi(), y, z, 1, ySlot, zSlot, ySide, zSide, this.weightNegative);
        return a.add(b);
    }

    private static final class Products {
        private final Value magnitude;
        private final long exponent;
        private final int latticeShift;
        private final Value[] coordinates;
        private final Value[] base;
        private final Value[] offsets;
        private final int[] latticeKeys;
        private final Value[] latticeProducts;
        private final SignedWords scratch;
        private int latticeCount;

        Products(Dyadic weight, long grid, Value[] coordinates, SignedWords scratch) {
            this.magnitude = new Value(weight.value().words(), false);
            this.exponent = weight.exponent() + grid;
            this.latticeShift = Math.toIntExact(-grid);
            this.coordinates = coordinates;
            this.base = new Value[coordinates.length];
            this.offsets = new Value[2 * coordinates.length];
            this.latticeKeys = new int[this.offsets.length];
            this.latticeProducts = new Value[this.offsets.length];
            this.scratch = scratch;
        }

        private Value offset(int axis, int side, int lattice) {
            int index = 2 * axis + side;
            Value cached = this.offsets[index];
            if (cached != null) {
                return cached;
            }
            if (this.base[axis] == null) {
                this.base[axis] = SignedWords.multiply(this.magnitude, this.coordinates[axis]);
            }
            this.scratch.clear();
            this.scratch.add(this.base[axis], false);
            if (lattice != 0) {
                this.scratch.add(this.latticeProduct(lattice), true);
            }
            cached = this.scratch.copy();
            this.offsets[index] = cached;
            return cached;
        }

        private Value latticeProduct(int lattice) {
            for (int i = 0; i < this.latticeCount; i++) {
                if (this.latticeKeys[i] == lattice) {
                    return this.latticeProducts[i];
                }
            }
            Value integer = new Value(new long[] { Math.abs((long) lattice) }, lattice < 0);
            Value term = SignedWords.shift(SignedWords.multiply(this.magnitude, integer), this.latticeShift);
            this.latticeKeys[this.latticeCount] = lattice;
            this.latticeProducts[this.latticeCount++] = term;
            return term;
        }

        Binary1280 gradient(int signs, int x, int y, int z, int xSide, int ySlot, int zSlot, int ySide,
                int zSide, boolean negativeWeight) {
            int sx = signs & 3;
            int sy = (signs >>> 2) & 3;
            int sz = (signs >>> 4) & 3;
            Value xTerm = sx == 0 ? SignedWords.ZERO : this.offset(0, xSide, x);
            Value yTerm = sy == 0 || ySlot < 0 ? SignedWords.ZERO : this.offset(ySlot, ySide, y);
            Value zTerm = sz == 0 ? SignedWords.ZERO : this.offset(zSlot, zSide, z);
            this.scratch.clear();
            this.scratch.add(xTerm, sx == 3);
            this.scratch.add(yTerm, sy == 3);
            this.scratch.add(zTerm, sz == 3);
            return this.scratch.round(negativeWeight, this.exponent);
        }
    }
}
