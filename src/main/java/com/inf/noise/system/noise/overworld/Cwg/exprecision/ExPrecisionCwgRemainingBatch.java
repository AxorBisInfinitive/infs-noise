package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import java.util.Arrays;

import com.inf.farlands.simulation.int1024.util.SectionBox;
import com.inf.noise.util.math.fixed.ProductWord;
import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;
import love.crysh.long2.binaries.binary1280.Binary1280;
import love.crysh.long2.binaries.binary1280.Binary1280Dyadic;
import love.crysh.long2.ints.Int1024;

/**
 * 一段的全部 {@code remaining}，按 X 层复用乘积求值。
 *
 * <p>
 * 固定一路噪声、一个八度和一个 X 角点之后，该列所有 YZ 角点用的是同一个 X 插值权重。参考实现因此对每个 YZ 角点各做
 * 一遍 {@code C * g} 与 {@code T * g}，而 {@code g} 是三个轴项的和。把乘法按加号分开之后，{@code W * F_i} 只与轴坐标
 * 有关：X 一份、Y 的 {@code cornersY} 份、Z 的 {@code cornersZ} 份，一个权重九份，两个权重十八份，取代原来每条 X 边
 * 两次乘法。
 *
 * <p>
 * 拆开合法的前提是梯度本身精确。判据 {@code H + 3 - q <= 1252} 保证三轴偏移之与都落进 1252 位精度，于是参考的那个
 * 梯度加法一次都不舍入，值就是 {@code F} 与格点的精确差。判据不成立时本轮不介入，采样器走逐角点求值。
 *
 * <p>
 * 每一步都按参考的顺序：每个乘积单独舍入，再相加；每阶的 body 乘 {@code 2^-k} 之后按阶号升序累加；归一化与
 * {@code selector} 分支都调密度里的同一处。
 *
 * <p>
 * 一个实例服务一段，不可跨线程共享：缓存与工作区都在里面。
 */
final class ExPrecisionCwgRemainingBatch {

    private static final Binary1280 ZERO = Binary1280.ZERO;

    private static final Binary1280 HALF = Binary1280.of(0.5);

    private static final Binary1280 TWO = Binary1280.of(2.0);

    /** 零幅值，给零乘积的舍入用，符号由权重决定。 */
    private static final long[] ZERO_MAGNITUDE = new long[ProductWord.LIMBS];

    /** 一侧权重的九个乘积与它的解码结果。 */
    private static final class Side {

        /** X 轴那一份。 */
        private final ProductWord.Product x;

        /** Y 轴逐坐标那一份。 */
        private final ProductWord.Product[] ys;

        /** Z 轴逐坐标那一份。 */
        private final ProductWord.Product[] zs;

        /** 权重的符号位。 */
        private final boolean negative;

        /** 权重的位权。 */
        private final long scale;

        /** 这一路的公共网格指数。 */
        private final int grid;

        /** 权重的尾数幅值，格点项要乘它。 */
        private final long[] magnitude;

        private final int top;

        Side(ProductWord.Product x, ProductWord.Product[] ys, ProductWord.Product[] zs, boolean negative, long scale,
                int grid, long[] magnitude, int top) {
            this.x = x;
            this.ys = ys;
            this.zs = zs;
            this.negative = negative;
            this.scale = scale;
            this.grid = grid;
            this.magnitude = magnitude;
            this.top = top;
        }
    }

    private final ExPrecisionCwgSimulationDensity density;

    /** selector、low、high 三路。depth 的竖直频率为零，不进批。 */
    private final ExPrecisionCwgNoise[] routes;

    private final ExPrecisionFlowProfile.Axes[] axes;

    private final ExPrecisionFlowProfile.Axis[][] xAxes;

    private final ExPrecisionFlowProfile.Axis[][] yAxes;

    private final ExPrecisionFlowProfile.Axis[][] zAxes;

    private final int[] octaves;

    private final int[] grid;

    private final int[] seed;

    private final Binary1280[] offset;

    private final Int1024[] xs;

    private final Int1024[] ys;

    private final Int1024[] zs;

    private final int cornersX;

    private final int cornersY;

    private final ProductWord word = new ProductWord();

    private final int[] signs = new int[3];

    ExPrecisionCwgRemainingBatch(ExPrecisionCwgSimulationDensity density, SectionBox box, int cellWidth,
            int cellHeight) {
        this.density = density;
        this.cornersX = SectionBox.SIZE / cellWidth + 1;
        this.cornersY = SectionBox.SIZE / cellHeight + 1;
        this.xs = new Int1024[this.cornersX];
        this.ys = new Int1024[this.cornersY];
        this.zs = new Int1024[this.cornersX];
        for (int index = 0; index < this.cornersX; index++) {
            this.xs[index] = box.originX().add(Int1024.of((long) index * cellWidth));
            this.zs[index] = box.originZ().add(Int1024.of((long) index * cellWidth));
        }
        for (int index = 0; index < this.cornersY; index++) {
            this.ys[index] = box.originY().add(Int1024.of((long) index * cellHeight));
        }
        this.routes = new ExPrecisionCwgNoise[] { density.selectorNoise(), density.lowNoise(), density.highNoise() };
        ExPrecisionFlowProfile.Axes[] shared = ExPrecisionFlowProfile.Axes.forDensity(density);
        this.axes = new ExPrecisionFlowProfile.Axes[] { shared[0], shared[1], shared[2] };
        this.xAxes = new ExPrecisionFlowProfile.Axis[this.routes.length][this.cornersX];
        this.yAxes = new ExPrecisionFlowProfile.Axis[this.routes.length][this.cornersY];
        this.zAxes = new ExPrecisionFlowProfile.Axis[this.routes.length][this.cornersX];
        for (int route = 0; route < this.routes.length; route++) {
            for (int index = 0; index < this.cornersX; index++) {
                this.xAxes[route][index] = this.axes[route].xAxis(this.xs[index]);
                this.zAxes[route][index] = this.axes[route].zAxis(this.zs[index]);
            }
            for (int index = 0; index < this.cornersY; index++) {
                this.yAxes[route][index] = this.axes[route].yAxis(this.ys[index]);
            }
        }
        this.octaves = new int[this.routes.length];
        this.grid = new int[this.routes.length];
        this.seed = new int[this.routes.length];
        this.offset = new Binary1280[this.routes.length];
        for (int route = 0; route < this.routes.length; route++) {
            ExPrecisionFlowNoise.Parameters parameters = this.routes[route].flow().parameters();
            this.octaves[route] = parameters.octaves();
            this.seed[route] = parameters.seed();
            this.offset[route] = parameters.gradientOffset().multiply(TWO);
        }
        this.grid[0] = density.selectorPlan().q();
        this.grid[1] = density.lowPlan().q();
        this.grid[2] = density.highPlan().q();
    }

    /** 求满一段。返回值的槽位与采样器同一套。 */
    Binary1280[] run() {
        int count = this.cornersX * this.cornersY * this.cornersX;
        Binary1280[] selectorSums = new Binary1280[count];
        Arrays.fill(selectorSums, ZERO);
        this.pass(0, null, selectorSums);
        Binary1280[] clamped = new Binary1280[count];
        boolean[] needLow = new boolean[count];
        boolean[] needHigh = new boolean[count];
        for (int slot = 0; slot < count; slot++) {
            Binary1280 normalized = this.routes[0].normalize(selectorSums[slot].multiply(HALF));
            clamped[slot] = this.density.selectorOf(normalized);
            ExPrecisionCwgSimulationDensity.Branch branch = this.density.branch(clamped[slot]);
            needLow[slot] = branch != ExPrecisionCwgSimulationDensity.Branch.HIGH;
            needHigh[slot] = branch != ExPrecisionCwgSimulationDensity.Branch.LOW;
        }
        Binary1280[] lowSums = new Binary1280[count];
        Arrays.fill(lowSums, ZERO);
        this.pass(1, needLow, lowSums);
        Binary1280[] highSums = new Binary1280[count];
        Arrays.fill(highSums, ZERO);
        this.pass(2, needHigh, highSums);
        Binary1280[] out = new Binary1280[count];
        for (int slot = 0; slot < count; slot++) {
            Binary1280 lowValue = needLow[slot] ? this.routes[1].normalize(lowSums[slot].multiply(HALF)) : ZERO;
            Binary1280 highValue = needHigh[slot] ? this.routes[2].normalize(highSums[slot].multiply(HALF)) : ZERO;
            out[slot] = this.density.remainingOf(clamped[slot], () -> lowValue, () -> highValue);
        }
        return out;
    }

    /**
     * 一路噪声的全部八度。外层阶、中层 X、内层 YZ，为的是让 X 那一列的乘积只建一次。
     *
     * <p>
     * 累加顺序与参考相同：每个角点按阶号升序，每阶的 body 乘 {@code 2^-k} 之后并进该角点的累加器。
     */
    private void pass(int route, boolean[] needs, Binary1280[] accumulator) {
        for (int octave = 0; octave < this.octaves[route]; octave++) {
            for (int i = 0; i < this.cornersX; i++) {
                if (!this.columnNeeded(i, needs)) {
                    continue;
                }
                ExPrecisionFlowNoise.AxisSample x = this.xAxes[route][i].sample(octave);
                Side complement = this.side(route, octave, i, x.complement());
                Side weight = this.side(route, octave, i, x.weight());
                for (int j = 0; j < this.cornersY; j++) {
                    for (int k = 0; k < this.cornersX; k++) {
                        int slot = (i * this.cornersY + j) * this.cornersX + k;
                        if (needs != null && !needs[slot]) {
                            continue;
                        }
                        Binary1280 body = this.body(route, octave, i, j, k, complement, weight);
                        accumulator[slot] = accumulator[slot].add(ExPrecisionFlowProfile.weighted(body, octave));
                    }
                }
            }
        }
    }

    /** 这一列有没有角点需要这一路。没有就不必建乘积。 */
    private boolean columnNeeded(int i, boolean[] needs) {
        if (needs == null) {
            return true;
        }
        for (int j = 0; j < this.cornersY; j++) {
            for (int k = 0; k < this.cornersX; k++) {
                if (needs[(i * this.cornersY + j) * this.cornersX + k]) {
                    return true;
                }
            }
        }
        return false;
    }

    /** 一侧权重的九个乘积。 */
    private Side side(int route, int octave, int i, Binary1280 weight) {
        boolean negative = weight.signBit();
        long scale = weight.scaleExponent();
        long[] magnitude = Binary1280Dyadic.magnitude(weight);
        int top = ProductWord.topOf(magnitude);
        int grid = this.grid[route];
        ProductWord.Product x = farlands$product(magnitude, top, negative, this.xAxes[route][i].scaled(octave),
                grid);
        ProductWord.Product[] ys = new ProductWord.Product[this.cornersY];
        for (int j = 0; j < this.cornersY; j++) {
            ys[j] = farlands$product(magnitude, top, negative, this.yAxes[route][j].scaled(octave), grid);
        }
        ProductWord.Product[] zs = new ProductWord.Product[this.cornersX];
        for (int k = 0; k < this.cornersX; k++) {
            zs[k] = farlands$product(magnitude, top, negative, this.zAxes[route][k].scaled(octave), grid);
        }
        return new Side(x, ys, zs, negative, scale, grid, magnitude, top);
    }

    /** {@code W * F} 的精确整数形式：权重尾数乘「缩放坐标除以公共网格」。 */
    private static ProductWord.Product farlands$product(long[] magnitude, int top, boolean weightNegative,
            Binary1280 scaled, int grid) {
        if (scaled.isZero()) {
            // 坐标恰在零上时该轴对乘积没有任何贡献，`W * g` 由格点项独自给出。
            return new ProductWord.Product(ZERO_MAGNITUDE, 0, false);
        }
        boolean scaledNegative = scaled.signBit();
        long shift = scaled.scaleExponent() - grid;
        long[] scaledMagnitude = Binary1280Dyadic.magnitude(scaled);
        long[] wide = ProductWord.shifted(scaledMagnitude, ProductWord.topOf(scaledMagnitude), (int) shift);
        return ProductWord.multiply(magnitude, top, wide, ProductWord.topOf(wide),
                weightNegative != scaledNegative);
    }

    /** 一个角点在一阶上的乘二后 body，逐句对应 {@code farlands$body}。 */
    private Binary1280 body(int route, int octave, int i, int j, int k, Side complement, Side weight) {
        ExPrecisionFlowNoise.AxisSample x = this.xAxes[route][i].sample(octave);
        ExPrecisionFlowNoise.AxisSample y = this.yAxes[route][j].sample(octave);
        ExPrecisionFlowNoise.AxisSample z = this.zAxes[route][k].sample(octave);
        int seed = this.seed[route] + octave;
        Binary1280 ix0 = this.edge(route, complement, weight, seed, x.lo(), x.hi(), y.lo(), z.lo(), j, k);
        Binary1280 ix1 = this.edge(route, complement, weight, seed, x.lo(), x.hi(), y.hi(), z.lo(), j, k);
        Binary1280 iy0 = farlands$lerp(ix0, ix1, y.weight(), y.complement());
        Binary1280 ix2 = this.edge(route, complement, weight, seed, x.lo(), x.hi(), y.lo(), z.hi(), j, k);
        Binary1280 ix3 = this.edge(route, complement, weight, seed, x.lo(), x.hi(), y.hi(), z.hi(), j, k);
        Binary1280 iy1 = farlands$lerp(ix2, ix3, y.weight(), y.complement());
        return farlands$lerp(iy0, iy1, z.weight(), z.complement()).add(this.offset[route]);
    }

    /**
     * 一条 X 边：低格点配补权重、高格点配权重，各重建一个乘积再相加。
     *
     * <p>
     * 参考是 {@code RN(RN(C * n0) + RN(T * n1))}；两个内层舍入由重建各给一次，外层加法留在这里。
     */
    private Binary1280 edge(int route, Side complement, Side weight, int seed, int xLo, int xHi, int yLattice,
            int zLattice, int j, int k) {
        Binary1280 low = this.reconstruct(route, complement, seed, xLo, yLattice, zLattice, j, k);
        Binary1280 high = this.reconstruct(route, weight, seed, xHi, yLattice, zLattice, j, k);
        return low.add(high);
    }

    /**
     * 一个格点的 {@code W * g}。
     *
     * <p>
     * {@code W * g = sum_i s_i (W * F_i) - W * (sum_i s_i L_i)}，两个和都在公共网格 {@code 2^q} 的整数域里做，之后
     * 只舍入一次。乘积按轴坐标取，格点只进第二个和：{@code F} 与该轴落在哪个格点无关。
     *
     * <p>
     * 格点项先乘后移：{@code L} 到 {@code 2^33} 时乘 {@code 2^s} 已经超出 {@code long}。
     */
    private Binary1280 reconstruct(int route, Side side, int seed, int xLattice, int yLattice, int zLattice,
            int j, int k) {
        this.routes[route].flow().doubledGradients(seed, xLattice, yLattice, zLattice, this.signs);
        this.word.clear();
        if (this.signs[0] != 0) {
            this.word.addProduct(side.x, this.signs[0] < 0);
        }
        if (this.signs[1] != 0) {
            this.word.addProduct(side.ys[j], this.signs[1] < 0);
        }
        if (this.signs[2] != 0) {
            this.word.addProduct(side.zs[k], this.signs[2] < 0);
        }
        long lattice = (long) this.signs[0] * xLattice + (long) this.signs[1] * yLattice
                + (long) this.signs[2] * zLattice;
        if (lattice != 0L) {
            // 这一项是减去的：`-sW * M * L * 2^s`。addScaled 会按 L 的符号再翻一次，所以这里传 sW 的反面，
            // 合起来才是「sW 与 L 同号则结果为负」。
            this.word.addScaled(side.magnitude, side.top, lattice, !side.negative, -side.grid);
        }
        if (this.word.isZero()) {
            return Binary1280Dyadic.roundDyadic(side.negative, ZERO_MAGNITUDE, 0L);
        }
        return Binary1280Dyadic.roundDyadic(this.word.isNegative(), this.word.magnitude(),
                side.scale + side.grid);
    }

    /** {@code (1 - t) * a + t * b}，与 {@code farlands$lerp} 同式。 */
    private static Binary1280 farlands$lerp(Binary1280 a, Binary1280 b, Binary1280 weight, Binary1280 complement) {
        return complement.multiply(a).add(weight.multiply(b));
    }
}
