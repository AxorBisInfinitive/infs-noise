package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import java.util.Arrays;
import java.util.Map;
import java.util.concurrent.ConcurrentHashMap;

import com.inf.noise.util.math.dyadic.Dyadic;
import com.inf.noise.util.math.dyadic.Interval53;
import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;

import love.crysh.long2.binaries.binary1280.Binary1280;
import love.crysh.long2.ints.Int1024;

/**
 * 冻结多项式掩码：按块取锚点，按角点算四路区间，按格插值成逐体素的材料结论。
 *
 * <p>
 * 与渐进会话的分工：会话按角点揭晓八度，这里把整个冻结后缀换成一个多项式的一阶展开，角点成本从「阶数乘八角点」掉到
 * 三次乘加。低阶前缀仍按原表达式树逐阶求，起点由 {@code FreezePlan} 给，前缀长度通常只有二到八阶。
 *
 * <p>
 * 误差三项：多项式的泰勒余项、53 位端点的向外舍入，以及参考表达式树自身的舍入。第三项按 {@code 2^-1240} 乘后缀的
 * 绝对包络补，它不能被端点的相对松弛盖住：相对松弛随端点走，这一项随包络走，而相消时端点远小于包络。
 *
 * <p>
 * 三处与方案文档对齐的处理：
 *
 * <ul>
 * <li><b>缓存按配置持有。</b>锚点、多项式与展开基底三张表都是本实例的字段，实例属于某个 level 的系统选择，所以缓存
 * 键不必再带维度与种子；文档要求的配置身份由实例身份承担。</li>
 * <li><b>depth 按 XZ 共享。</b>depth 的竖直频率为零，同一 {@code (i, k)} 上的三个 j 得到同一区间，只算一次。</li>
 * <li><b>未决格用更小的块重认证一次。</b>首遍按 256 的块，未决格改用「以该格原点为锚点、边长为格长」的块，臂长从
 * {@code 256} 掉到 {@code 4} 到 {@code 16}，余项按臂长平方缩小，而冻结判定在更小的范围上更容易成立。重试只补首遍
 * 未决的位置。</li>
 * </ul>
 *
 * <p>
 * 只出材料结论，不出真实密度。插值按原 Y、X、Z 顺序、Z 用已舍入步长递推，与 {@code fillCell} 同形。
 */
final class ExPrecisionCwgMask {

    private static final int SECTION_SIZE = 16;

    /** {@code origin + 16} 仍不越过 Int1024 正端的上界；越过就整段退回。 */
    private static final Int1024 LAST_SAFE_ORIGIN = Int1024.MAX_VALUE.subtract(Int1024.of((long) SECTION_SIZE));

    /** 锚点缓存上限。每块每路约 112 个 dyadic 系数加锚点，量级在百 KB。 */
    private static final int ANCHOR_CAPACITY = 16;

    /** 多项式缓存上限。按 (路, 起点) 登记，超了整表清，命中率不受影响。 */
    private static final int POLYNOMIAL_CAPACITY = 64;

    private final ExPrecisionCwgSimulationDensity density;

    private final ExPrecisionCwgNoise[] routes;

    private final Interval53.Interval[] normalization;

    private final Map<AnchorKey, TileAnchor> anchors = new ConcurrentHashMap<>();

    private final Map<PolynomialKey, FrozenPolynomial> polynomials = new ConcurrentHashMap<>();

    private final Map<BasisKey, FrozenPolynomial.WeightBasis> bases = new ConcurrentHashMap<>();

    /** 锚点键：块原点加边长。边长进键是因为重试会按格长另建一档。 */
    private record AnchorKey(Int1024 x, Int1024 y, Int1024 z, int size) {
    }

    /** 多项式键：路号加冻结起点。 */
    private record PolynomialKey(int route, int start) {
    }

    /** 基底键：三轴频率位模式加起点与阶数。频率相同的两路因此共用一份基底。 */
    private record BasisKey(long x, long y, long z, int start, int octaves) {
    }

    ExPrecisionCwgMask(ExPrecisionCwgSimulationDensity density) {
        this.density = density;
        this.routes = new ExPrecisionCwgNoise[] { density.selectorNoise(), density.lowNoise(),
                density.highNoise(), density.depthNoise() };
        this.normalization = new Interval53.Interval[this.routes.length];
        for (int route = 0; route < this.routes.length; route++) {
            this.normalization[route] = Interval53.spanOf(this.routes[route].normalization());
        }
    }

    /** 填一段的掩码。任一条件不成立都返回 {@code false}，采样器退回会话路径。 */
    boolean mask(Int1024 originX, Int1024 originY, Int1024 originZ, int cellWidth, int cellHeight,
            boolean[] decided, boolean[] solid) {
        // 段外那一圈角点取到 origin + 16；正端回绕时整段退回，否则会取到负端的坐标。
        if (originX.compareTo(LAST_SAFE_ORIGIN) > 0 || originY.compareTo(LAST_SAFE_ORIGIN) > 0
                || originZ.compareTo(LAST_SAFE_ORIGIN) > 0) {
            return false;
        }
        Int1024 tileX = originX.shift(-8).shift(8);
        Int1024 tileY = originY.shift(-8).shift(8);
        Int1024 tileZ = originZ.shift(-8).shift(8);
        TileAnchor anchor = this.anchor(tileX, tileY, tileZ, TileAnchor.TILE);
        if (anchor == null) {
            return false;
        }
        ExPrecisionFlowProfile.Axes[] axes = ExPrecisionFlowProfile.Axes.forDensity(this.density);
        ExPrecisionFlowNoise.Octave scratch = new ExPrecisionFlowNoise.Octave();
        int cornersX = SECTION_SIZE / cellWidth + 1;
        int cornersY = SECTION_SIZE / cellHeight + 1;
        Interval53.Interval[] corners = new Interval53.Interval[cornersX * cornersY * cornersX];
        Interval53.Interval[] depthCorners = new Interval53.Interval[cornersX * cornersX];
        for (int i = 0; i < cornersX; i++) {
            Int1024 x = originX.add(Int1024.of((long) i * cellWidth));
            for (int j = 0; j < cornersY; j++) {
                Int1024 y = originY.add(Int1024.of((long) j * cellHeight));
                for (int k = 0; k < cornersX; k++) {
                    Int1024 z = originZ.add(Int1024.of((long) k * cellWidth));
                    corners[(i * cornersY + j) * cornersX + k] = this.corner(anchor, x, y, z, axes, scratch, depthCorners,
                            i * cornersX + k);
                }
            }
        }
        Interval53.End[] widthFractions = fractions(cellWidth);
        Interval53.End[] heightFractions = fractions(cellHeight);
        Interval53.End inverseWidth = Interval53.of(Dyadic.powerOfTwo(-log2(cellWidth)), false);
        int cellsX = SECTION_SIZE / cellWidth;
        int cellsY = SECTION_SIZE / cellHeight;
        for (int jc = 0; jc < cellsY; jc++) {
            for (int kc = 0; kc < cellsX; kc++) {
                for (int ic = 0; ic < cellsX; ic++) {
                    int baseX = ic * cellWidth;
                    int baseY = jc * cellHeight;
                    int baseZ = kc * cellWidth;
                    this.interpolateCell(at(corners, ic, jc, kc, cornersY, cornersX),
                            at(corners, ic + 1, jc, kc, cornersY, cornersX),
                            at(corners, ic, jc + 1, kc, cornersY, cornersX),
                            at(corners, ic + 1, jc + 1, kc, cornersY, cornersX),
                            at(corners, ic, jc, kc + 1, cornersY, cornersX),
                            at(corners, ic + 1, jc, kc + 1, cornersY, cornersX),
                            at(corners, ic, jc + 1, kc + 1, cornersY, cornersX),
                            at(corners, ic + 1, jc + 1, kc + 1, cornersY, cornersX), baseX, baseY, baseZ,
                            cellWidth, cellHeight, widthFractions, heightFractions, inverseWidth, decided, solid);
                }
            }
        }
        this.retry(originX, originY, originZ, cellWidth, cellHeight, widthFractions, heightFractions,
                inverseWidth, axes, scratch, decided, solid);
        return true;
    }

    /**
     * 未决格的第二次认证：换成以该格原点为锚点、边长等于格长的块。
     *
     * <p>臂长从 256 掉到 4 到 16，余项按臂长平方缩小一个数量级以上，而冻结判定在更小的范围上更容易成立。只补首遍
     * 未决的位置，已决的不重写。
     */
    private void retry(Int1024 originX, Int1024 originY, Int1024 originZ, int cellWidth, int cellHeight,
            Interval53.End[] widthFractions, Interval53.End[] heightFractions, Interval53.End inverseWidth,
            ExPrecisionFlowProfile.Axes[] axes, ExPrecisionFlowNoise.Octave scratch,
            boolean[] decided, boolean[] solid) {
        int size = Math.max(cellWidth, cellHeight);
        if (size >= TileAnchor.TILE) {
            return;
        }
        int cellsX = SECTION_SIZE / cellWidth;
        int cellsY = SECTION_SIZE / cellHeight;
        Interval53.Interval[] depthCorners = new Interval53.Interval[4];
        for (int jc = 0; jc < cellsY; jc++) {
            for (int kc = 0; kc < cellsX; kc++) {
                for (int ic = 0; ic < cellsX; ic++) {
                    if (cellDecided(decided, ic, jc, kc, cellWidth, cellHeight)) {
                        continue;
                    }
                    // 这四槽的槽号是「相对当前 cell 原点」的 XZ 象限，换一个 cell 就不成立：不清空会把上一个 cell
                    // 的 depth 区间带进来，而 depth 只按 XZ 取值，症状是整格材料判错。
                    Arrays.fill(depthCorners, null);
                    Int1024 cellX = originX.add(Int1024.of((long) ic * cellWidth));
                    Int1024 cellY = originY.add(Int1024.of((long) jc * cellHeight));
                    Int1024 cellZ = originZ.add(Int1024.of((long) kc * cellWidth));
                    if (cellX.compareTo(LAST_SAFE_ORIGIN) > 0 || cellY.compareTo(LAST_SAFE_ORIGIN) > 0
                            || cellZ.compareTo(LAST_SAFE_ORIGIN) > 0) {
                        continue;
                    }
                    TileAnchor anchor = this.anchor(cellX, cellY, cellZ, size);
                    if (anchor == null) {
                        continue;
                    }
                    Interval53.Interval[] corner = new Interval53.Interval[8];
                    for (int di = 0; di <= 1; di++) {
                        Int1024 x = cellX.add(Int1024.of((long) di * cellWidth));
                        for (int dj = 0; dj <= 1; dj++) {
                            Int1024 y = cellY.add(Int1024.of((long) dj * cellHeight));
                            for (int dk = 0; dk <= 1; dk++) {
                                Int1024 z = cellZ.add(Int1024.of((long) dk * cellWidth));
                                corner[(di << 2) | (dj << 1) | dk] = this.corner(anchor, x, y, z, axes, scratch, depthCorners,
                                        di * 2 + dk);
                            }
                        }
                    }
                    this.interpolateCell(corner[0], corner[4], corner[2], corner[6], corner[1], corner[5],
                            corner[3], corner[7], ic * cellWidth, jc * cellHeight, kc * cellWidth, cellWidth,
                            cellHeight, widthFractions, heightFractions, inverseWidth, decided, solid);
                }
            }
        }
    }

    /** 该格的体素是否全部已决。 */
    private static boolean cellDecided(boolean[] decided, int ic, int jc, int kc, int cellWidth, int cellHeight) {
        for (int ly = 0; ly < cellHeight; ly++) {
            int y = jc * cellHeight + ly;
            for (int lx = 0; lx < cellWidth; lx++) {
                int x = ic * cellWidth + lx;
                for (int lz = 0; lz < cellWidth; lz++) {
                    if (!decided[(x << 8) | (y << 4) | (kc * cellWidth + lz)]) {
                        return false;
                    }
                }
            }
        }
        return true;
    }

    /**
     * 一个格的插值，八个角点的区间由调用方给。
     *
     * <p>Y 级四个差值、X 级两个差值提到循环外，Z 级按已舍入步长递推，与 {@code fillCell} 同形。只写未决位置。
     */
    private void interpolateCell(Interval53.Interval n000, Interval53.Interval n100, Interval53.Interval n010,
            Interval53.Interval n110, Interval53.Interval n001, Interval53.Interval n101, Interval53.Interval n011,
            Interval53.Interval n111, int baseX, int baseY, int baseZ, int cellWidth, int cellHeight,
            Interval53.End[] widthFractions, Interval53.End[] heightFractions, Interval53.End inverseWidth,
            boolean[] decided, boolean[] solid) {
        Interval53.Interval deltaXZ00 = n010.subtract(n000);
        Interval53.Interval deltaXZ10 = n110.subtract(n100);
        Interval53.Interval deltaXZ01 = n011.subtract(n001);
        Interval53.Interval deltaXZ11 = n111.subtract(n101);
        for (int ly = 0; ly < cellHeight; ly++) {
            int y = baseY + ly;
            Interval53.End fy = heightFractions[ly];
            Interval53.Interval valueXZ00 = n000.add(deltaXZ00.multiplyBy(fy));
            Interval53.Interval valueXZ10 = n100.add(deltaXZ10.multiplyBy(fy));
            Interval53.Interval valueXZ01 = n001.add(deltaXZ01.multiplyBy(fy));
            Interval53.Interval valueXZ11 = n101.add(deltaXZ11.multiplyBy(fy));
            Interval53.Interval deltaZ0 = valueXZ10.subtract(valueXZ00);
            Interval53.Interval deltaZ1 = valueXZ11.subtract(valueXZ01);
            for (int lx = 0; lx < cellWidth; lx++) {
                int x = baseX + lx;
                Interval53.End fx = widthFractions[lx];
                Interval53.Interval valueZ0 = valueXZ00.add(deltaZ0.multiplyBy(fx));
                Interval53.Interval valueZ1 = valueXZ01.add(deltaZ1.multiplyBy(fx));
                Interval53.Interval step = valueZ1.subtract(valueZ0).multiplyBy(inverseWidth);
                Interval53.Interval value = valueZ0;
                for (int lz = 0; lz < cellWidth; lz++) {
                    write(decided, solid, x, y, baseZ + lz, value);
                    if (lz != cellWidth - 1) {
                        value = value.add(step);
                    }
                }
            }
        }
    }

    /** 一个角点的最终密度区间。 */
    private Interval53.Interval corner(TileAnchor anchor, Int1024 x, Int1024 y, Int1024 z,
            ExPrecisionFlowProfile.Axes[] axes, ExPrecisionFlowNoise.Octave scratch,
            Interval53.Interval[] depthCorners, int depthSlot) {
        long dx = x.subtract(anchor.originX()).toLong();
        long dy = y.subtract(anchor.originY()).toLong();
        long dz = z.subtract(anchor.originZ()).toLong();
        Interval53.Interval[] normalized = new Interval53.Interval[this.routes.length];
        for (int route = 0; route < this.routes.length; route++) {
            if (route == 3) {
                // depth 的竖直频率为零，同一 (i, k) 上三个 j 同值，只算一次。
                Interval53.Interval cached = depthCorners[depthSlot];
                if (cached == null) {
                    cached = routeInterval(anchor, route, x, y, z, dx, dy, dz, axes[route], scratch);
                    depthCorners[depthSlot] = cached;
                }
                normalized[route] = cached;
                continue;
            }
            normalized[route] = routeInterval(anchor, route, x, y, z, dx, dy, dz, axes[route], scratch);
        }
        Interval53.Interval remaining = this.density.remainingInterval(normalized[0], normalized[1],
                normalized[2]);
        Interval53.Interval separable = this.density.separableInterval(normalized[3]);
        return this.density.combineInterval(remaining, separable, y);
    }

    /** 一路在某个角点上的归一化区间：前缀加后缀，再按原式的收尾折回。 */
    private Interval53.Interval routeInterval(TileAnchor anchor, int route, Int1024 x, Int1024 y, Int1024 z,
            long dx, long dy, long dz, ExPrecisionFlowProfile.Axes axes, ExPrecisionFlowNoise.Octave scratch) {
        TileAnchor.Route state = anchor.route(route);
        int stop = anchor.start(route);
        Interval53.Interval doubled;
        if (state.polynomial() == null) {
            // 整路未揭晓，只需原会话第一次读取的上下界。
            Binary1280[] prefix = axes.profile(x, y, z, stop).initialBounds(null);
            doubled = Interval53.between(prefix[0], prefix[1]);
        } else {
            Binary1280 prefix = stop == 0 ? Binary1280.ZERO
                    : axes.profile(x, y, z, stop).exactPrefix(this.routes[route].flow(), scratch);
            doubled = Interval53.point(prefix).add(tail(state, dx, dy, dz));
        }
        doubled = doubled.add(treeRounding(doubled, state.envelope()));
        // 乘二分之一回到参考值，再乘归一化系数、减一。
        return doubled.scale(-1).multiply(this.normalization[route]).subtract(Interval53.point(1L));
    }

    /** 取该块的锚点。三张表都按本实例持有，缓存键因此不必带维度与配置身份。 */
    private TileAnchor anchor(Int1024 tileX, Int1024 tileY, Int1024 tileZ, int size) {
        AnchorKey key = new AnchorKey(tileX, tileY, tileZ, size);
        TileAnchor cached = this.anchors.get(key);
        if (cached != null) {
            return cached;
        }
        TileAnchor built = TileAnchor.build(this.routes, tileX, tileY, tileZ, size, this::polynomial);
        if (built == null) {
            return null;
        }
        if (this.anchors.size() >= ANCHOR_CAPACITY) {
            this.anchors.clear();
        }
        this.anchors.put(key, built);
        return built;
    }

    /**
     * 取某路从某起点起的多项式。
     *
     * <p>
     * 展开基底按频率位模式缓存：默认参数下 low 与 high 的频率全同，两路因此共用同一份基底，各自只保留种子导出的仿射项。
     */
    private FrozenPolynomial polynomial(int route, int start) {
        ExPrecisionFlowNoise flow = this.routes[route].flow();
        ExPrecisionFlowNoise.Parameters parameters = flow.parameters();
        if (start >= parameters.octaves()) {
            return null;
        }
        PolynomialKey key = new PolynomialKey(route, start);
        FrozenPolynomial cached = this.polynomials.get(key);
        if (cached != null) {
            return cached;
        }
        BasisKey basisKey = new BasisKey(Double.doubleToRawLongBits(parameters.frequencyX().toDouble()),
                Double.doubleToRawLongBits(parameters.frequencyY().toDouble()),
                Double.doubleToRawLongBits(parameters.frequencyZ().toDouble()), start, parameters.octaves());
        FrozenPolynomial.WeightBasis basis = this.bases.get(basisKey);
        if (basis == null) {
            basis = FrozenPolynomial.WeightBasis.compile(parameters, start);
            if (basis == null) {
                return null;
            }
            if (this.bases.size() >= POLYNOMIAL_CAPACITY) {
                this.bases.clear();
            }
            this.bases.put(basisKey, basis);
        }
        FrozenPolynomial built = FrozenPolynomial.compile(flow, basis);
        if (built == null) {
            return null;
        }
        if (this.polynomials.size() >= POLYNOMIAL_CAPACITY) {
            this.polynomials.clear();
        }
        this.polynomials.put(key, built);
        return built;
    }

    /**
     * 参考表达式树自身的舍入余量：{@code ±2^-1240 * (|端点| + Σ Q_k)}，向外取整。
     *
     * <p>
     * 这一项不能省，也不能指望被端点的相对松弛盖住：相对的松弛随端点走，而这一项随后缀的绝对包络 {@code A} 走。相消
     * 时端点远小于 {@code A}，两者差着数量级，而穹顶平面附近正是相消区。
     */
    private static Interval53.Interval treeRounding(Interval53.Interval value, Interval53.End envelope) {
        Interval53.End magnitude = maxEnd(absEnd(value.low()), absEnd(value.high()));
        // 走区间加法取上界，不用裸的 End 相加：后者会按 double 舍入，可能比真实和小一个 ulp，而这一项是上界，不能偏小。
        Interval53.End high = new Interval53.Interval(magnitude, magnitude)
                .add(new Interval53.Interval(envelope, envelope)).high();
        if (high.isZero()) {
            return new Interval53.Interval(Interval53.End.ZERO, Interval53.End.ZERO);
        }
        high = new Interval53.Interval(high, high).scale(-1240).widen().high();
        return new Interval53.Interval(high.negate(), high);
    }

    private static Interval53.End absEnd(Interval53.End value) {
        return value.mantissa() < 0.0 ? value.negate() : value;
    }

    private static Interval53.End maxEnd(Interval53.End first, Interval53.End second) {
        return first.compareTo(second) >= 0 ? first : second;
    }

    /** 该路在该偏移处的后缀区间：{@code P(O) + ∇P(O)·δ ± R_T}。 */
    private static Interval53.Interval tail(TileAnchor.Route route, long dx, long dy, long dz) {
        Interval53.Interval value = route.value()
                .add(route.gradient()[0].multiply(Interval53.point(dx)))
                .add(route.gradient()[1].multiply(Interval53.point(dy)))
                .add(route.gradient()[2].multiply(Interval53.point(dz)));
        Interval53.End error = route.remainder();
        return value.add(new Interval53.Interval(error.negate(), error));
    }

    /** 写一格的结论；两侧都判不出来就留着未决。 */
    private static void write(boolean[] decided, boolean[] solid, int x, int y, int z, Interval53.Interval value) {
        int index = (x << 8) | (y << 4) | z;
        if (decided[index]) {
            return;
        }
        if (value.whollyPositive()) {
            decided[index] = true;
            solid[index] = true;
        } else if (value.whollyAtOrBelow()) {
            decided[index] = true;
            solid[index] = false;
        }
    }

    private static Interval53.Interval at(Interval53.Interval[] corners, int i, int j, int k, int cornersY,
            int cornersZ) {
        return corners[(i * cornersY + j) * cornersZ + k];
    }

    /** {@code offset / cell}，cell 是 4、8、16 之一，二进制可表示，所以精确。 */
    private static Interval53.End[] fractions(int cell) {
        Interval53.End[] out = new Interval53.End[cell];
        int shift = -log2(cell);
        for (int offset = 0; offset < cell; offset++) {
            out[offset] = Interval53.of(Dyadic.of((long) offset).multiply(Dyadic.powerOfTwo(shift)), false);
        }
        return out;
    }

    private static int log2(int cell) {
        return 31 - Integer.numberOfLeadingZeros(cell);
    }
}
