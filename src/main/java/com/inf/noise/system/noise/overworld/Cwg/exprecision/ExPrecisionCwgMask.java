package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import java.util.Arrays;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.CompletableFuture;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ConcurrentLinkedQueue;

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

    /** 细锚点需要重新求角点区间，每段最多尝试四格。 */
    private static final int MAX_RETRY_CELLS = 4;

    private final ExPrecisionCwgSimulationDensity density;

    private final ExPrecisionCwgNoise[] routes;

    private final Interval53.Interval[] normalization;

    private final ExPrecisionCwgSimulationDensity.IntervalOps intervalOps;

    private final Map<AnchorKey, CompletableFuture<TileAnchor>> anchors = new ConcurrentHashMap<>();
    private final ConcurrentLinkedQueue<AnchorKey> completedAnchors = new ConcurrentLinkedQueue<>();

    // 每个实例的参数固定，键空间受路数和八度数限制。连编译失败也记住。
    private final Map<PolynomialKey, Optional<FrozenPolynomial>> polynomials = new ConcurrentHashMap<>();
    private final Map<BasisKey, Optional<FrozenPolynomial.WeightBasis>> bases = new ConcurrentHashMap<>();

    /** 段间共享的整块锚点键。 */
    private record AnchorKey(Int1024 x, Int1024 y, Int1024 z) {
    }

    /** 多项式键：路号加冻结起点。 */
    private record PolynomialKey(int route, int start) {
    }

    /** 基底键：三轴频率位模式加起点与阶数。频率相同的两路因此共用一份基底。 */
    private record BasisKey(long x, long y, long z, int start, int octaves) {
    }

    ExPrecisionCwgMask(ExPrecisionCwgSimulationDensity density) {
        this.density = density;
        this.intervalOps = density.intervalOps();
        this.routes = new ExPrecisionCwgNoise[] { density.selectorNoise(), density.lowNoise(),
                density.highNoise(), density.depthNoise() };
        this.normalization = new Interval53.Interval[this.routes.length];
        for (int route = 0; route < this.routes.length; route++) {
            this.normalization[route] = Interval53.spanOf(this.routes[route].normalization());
        }
    }

    /** 填一段的掩码。任一条件不成立都返回 {@code false}，采样器退回会话路径。 */
    boolean mask(ExPrecisionCwgSectionSession session, Int1024 originX, Int1024 originY, Int1024 originZ,
            int cellWidth, int cellHeight,
            boolean[] decided, boolean[] solid) {
        // 段外那一圈角点取到 origin + 16；正端回绕时整段退回，否则会取到负端的坐标。
        if (originX.compareTo(LAST_SAFE_ORIGIN) > 0 || originY.compareTo(LAST_SAFE_ORIGIN) > 0
                || originZ.compareTo(LAST_SAFE_ORIGIN) > 0) {
            return false;
        }
        Int1024 tileX = originX.shift(-8).shift(8);
        Int1024 tileY = originY.shift(-8).shift(8);
        Int1024 tileZ = originZ.shift(-8).shift(8);
        TileAnchor anchor = this.anchor(tileX, tileY, tileZ);
        if (anchor == null) {
            return false;
        }
        int cornersX = SECTION_SIZE / cellWidth + 1;
        int cornersY = SECTION_SIZE / cellHeight + 1;
        Interval53.Interval[] corners = new Interval53.Interval[cornersX * cornersY * cornersX];
        Interval53.Interval[] depthCorners = new Interval53.Interval[cornersX * cornersX];
        for (int i = 0; i < cornersX; i++) {
            for (int j = 0; j < cornersY; j++) {
                for (int k = 0; k < cornersX; k++) {
                    corners[session.slot(i, j, k)] = this.corner(anchor, session, i, j, k, depthCorners,
                            i * cornersX + k, i * cornersX + k);
                }
            }
        }
        Interval53.End[] widthFractions = fractions(cellWidth);
        Interval53.End[] heightFractions = fractions(cellHeight);
        Interval53.End inverseWidth = Interval53.of(Dyadic.powerOfTwo(-log2(cellWidth)), false);
        int cellsX = SECTION_SIZE / cellWidth;
        int cellsY = SECTION_SIZE / cellHeight;
        boolean anyDecided = false;
        for (int jc = 0; jc < cellsY; jc++) {
            for (int kc = 0; kc < cellsX; kc++) {
                for (int ic = 0; ic < cellsX; ic++) {
                    int baseX = ic * cellWidth;
                    int baseY = jc * cellHeight;
                    int baseZ = kc * cellWidth;
                    anyDecided |= this.interpolateCell(at(corners, ic, jc, kc, cornersY, cornersX),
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
        // 首遍整段无进展时，直接把未决掩码交给采样器补精确值。
        if (anyDecided) {
            this.retry(originX, originY, originZ, cellWidth, cellHeight, widthFractions, heightFractions,
                    inverseWidth, session, decided, solid);
        }
        return true;
    }

    /**
     * 未决格的第二次认证：换成以该格原点为锚点、边长等于格长的块。
     *
     * <p>锚点缩小后可收紧余项。预算按尝试次数扣除，构建失败也计入。细锚点只用于本次重试，整块锚点仍供邻段复用。
     */
    private void retry(Int1024 originX, Int1024 originY, Int1024 originZ, int cellWidth, int cellHeight,
            Interval53.End[] widthFractions, Interval53.End[] heightFractions, Interval53.End inverseWidth,
            ExPrecisionCwgSectionSession session, boolean[] decided, boolean[] solid) {
        int size = Math.max(cellWidth, cellHeight);
        if (size >= TileAnchor.TILE) {
            return;
        }
        int cellsX = SECTION_SIZE / cellWidth;
        int cellsY = SECTION_SIZE / cellHeight;
        int budget = MAX_RETRY_CELLS;
        Interval53.Interval[] depthCorners = new Interval53.Interval[4];
        Interval53.Interval[] corner = new Interval53.Interval[8];
        for (int jc = 0; jc < cellsY; jc++) {
            for (int kc = 0; kc < cellsX; kc++) {
                for (int ic = 0; ic < cellsX; ic++) {
                    if (!partiallyDecided(decided, ic, jc, kc, cellWidth, cellHeight)) {
                        continue;
                    }
                    if (budget == 0) {
                        return;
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
                    budget--;
                    TileAnchor anchor = TileAnchor.build(this.routes, cellX, cellY, cellZ, size, this::polynomial);
                    if (anchor == null) {
                        continue;
                    }
                    int cornersX = cellsX + 1;
                    for (int di = 0; di <= 1; di++) {
                        for (int dj = 0; dj <= 1; dj++) {
                            for (int dk = 0; dk <= 1; dk++) {
                                int depthSlot = (ic + di) * cornersX + kc + dk;
                                corner[(di << 2) | (dj << 1) | dk] = this.corner(anchor, session, ic + di,
                                        jc + dj, kc + dk, depthCorners, di * 2 + dk, depthSlot);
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

    private static boolean partiallyDecided(boolean[] decided, int ic, int jc, int kc, int cellWidth,
            int cellHeight) {
        boolean foundDecided = false;
        boolean foundUndecided = false;
        for (int ly = 0; ly < cellHeight; ly++) {
            int y = jc * cellHeight + ly;
            for (int lx = 0; lx < cellWidth; lx++) {
                int x = ic * cellWidth + lx;
                for (int lz = 0; lz < cellWidth; lz++) {
                    boolean value = decided[(x << 8) | (y << 4) | (kc * cellWidth + lz)];
                    foundDecided |= value;
                    foundUndecided |= !value;
                    if (foundDecided && foundUndecided) {
                        return true;
                    }
                }
            }
        }
        return false;
    }

    /**
     * 一个格的插值，八个角点的区间由调用方给。
     *
     * <p>Y 级四个差值、X 级两个差值提到循环外，Z 级按已舍入步长递推，与 {@code fillCell} 同形。只写未决位置。
     */
    private boolean interpolateCell(Interval53.Interval n000, Interval53.Interval n100, Interval53.Interval n010,
            Interval53.Interval n110, Interval53.Interval n001, Interval53.Interval n101, Interval53.Interval n011,
            Interval53.Interval n111, int baseX, int baseY, int baseZ, int cellWidth, int cellHeight,
            Interval53.End[] widthFractions, Interval53.End[] heightFractions, Interval53.End inverseWidth,
            boolean[] decided, boolean[] solid) {
        // 八角区间都跨材料门槛时，整格先留作未决，省掉宽区间的逐体素传播。
        if (straddlesThreshold(n000) && straddlesThreshold(n100) && straddlesThreshold(n010)
                && straddlesThreshold(n110) && straddlesThreshold(n001) && straddlesThreshold(n101)
                && straddlesThreshold(n011) && straddlesThreshold(n111)) {
            return false;
        }
        // 先用已有的角点包络证明整格同号，省掉整格的区间插值。
        if ((n000.whollyPositive() && n100.whollyPositive() && n010.whollyPositive() && n110.whollyPositive()
                && n001.whollyPositive() && n101.whollyPositive() && n011.whollyPositive() && n111.whollyPositive())
                || (n000.whollyAtOrBelow() && n100.whollyAtOrBelow() && n010.whollyAtOrBelow()
                        && n110.whollyAtOrBelow() && n001.whollyAtOrBelow() && n101.whollyAtOrBelow()
                        && n011.whollyAtOrBelow() && n111.whollyAtOrBelow())) {
            Interval53.Interval hull = n000.hull(n100).hull(n010).hull(n110).hull(n001).hull(n101).hull(n011)
                    .hull(n111).widenForInterpolation();
            boolean positive = hull.whollyPositive();
            if (positive || hull.whollyAtOrBelow()) {
                for (int lx = 0; lx < cellWidth; lx++) {
                    for (int ly = 0; ly < cellHeight; ly++) {
                        int start = ((baseX + lx) << 8) | ((baseY + ly) << 4) | baseZ;
                        for (int slot = start; slot < start + cellWidth; slot++) {
                            if (!decided[slot]) {
                                decided[slot] = true;
                                solid[slot] = positive;
                            }
                        }
                    }
                }
                return true;
            }
        }
        boolean anyDecided = false;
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
                    anyDecided |= write(decided, solid, x, y, baseZ + lz, value);
                    if (lz != cellWidth - 1) {
                        value = value.add(step);
                    }
                }
            }
        }
        return anyDecided;
    }

    private static boolean straddlesThreshold(Interval53.Interval value) {
        return !value.whollyPositive() && !value.whollyAtOrBelow();
    }

    /** 一个角点的最终密度区间。只有 selector 覆盖到的一侧需要求值。 */
    private Interval53.Interval corner(TileAnchor anchor, ExPrecisionCwgSectionSession session, int i, int j,
            int k, Interval53.Interval[] depthCorners, int depthCacheSlot, int depthSlot) {
        int slot = session.slot(i, j, k);
        long dx = session.x(i).subtract(anchor.originX()).toLong();
        long dy = session.y(j).subtract(anchor.originY()).toLong();
        long dz = session.z(k).subtract(anchor.originZ()).toLong();
        Interval53.Interval selector = this.density.selectorInterval(
                this.routeInterval(anchor, session, 0, slot, dx, dy, dz), this.intervalOps);
        Interval53.Interval low = this.density.usesLow(selector)
                ? this.routeInterval(anchor, session, 1, slot, dx, dy, dz) : null;
        Interval53.Interval high = this.density.usesHigh(selector)
                ? this.routeInterval(anchor, session, 2, slot, dx, dy, dz) : null;
        Interval53.Interval separable = depthCorners[depthCacheSlot];
        if (separable == null) {
            separable = this.density.separableInterval(
                    this.routeInterval(anchor, session, ExPrecisionCwgSectionSession.DEPTH, depthSlot, dx, 0L, dz),
                    this.intervalOps);
            depthCorners[depthCacheSlot] = separable;
        }
        return session.combineInterval(this.density.remainingInterval(selector, low, high, this.intervalOps),
                separable, this.intervalOps.height(), j);
    }

    private Interval53.Interval routeInterval(TileAnchor anchor, ExPrecisionCwgSectionSession session,
            int route, int slot, long dx, long dy, long dz) {
        TileAnchor.Route state = anchor.route(route);
        Interval53.Interval doubled;
        if (state.polynomial() == null) {
            doubled = session.initialBounds(route, slot);
        } else {
            Binary1280 prefix = session.exactPrefix(route, slot, state.start());
            doubled = Interval53.point(prefix).add(tail(state, dx, dy, dz));
        }
        doubled = doubled.add(treeRounding(doubled, state.envelope()));
        return doubled.scale(-1).multiply(this.normalization[route]).subtract(Interval53.point(1L));
    }

    /** 同一整块只构建一次。完成项按加入顺序淘汰，细锚点不占这个缓存。 */
    private TileAnchor anchor(Int1024 tileX, Int1024 tileY, Int1024 tileZ) {
        AnchorKey key = new AnchorKey(tileX, tileY, tileZ);
        CompletableFuture<TileAnchor> result = this.anchors.get(key);
        if (result != null) {
            return result.join();
        }
        CompletableFuture<TileAnchor> loading = new CompletableFuture<>();
        result = this.anchors.putIfAbsent(key, loading);
        if (result != null) {
            return result.join();
        }
        try {
            TileAnchor built = TileAnchor.build(this.routes, tileX, tileY, tileZ, TileAnchor.TILE, this::polynomial);
            loading.complete(built);
            this.completedAnchors.add(key);
            while (this.anchors.size() > ANCHOR_CAPACITY) {
                AnchorKey oldest = this.completedAnchors.poll();
                if (oldest == null) {
                    break;
                }
                this.anchors.remove(oldest);
            }
            return built;
        } catch (RuntimeException | Error failure) {
            loading.completeExceptionally(failure);
            this.anchors.remove(key, loading);
            throw failure;
        }
    }

    private FrozenPolynomial polynomial(int route, int start) {
        ExPrecisionFlowNoise flow = this.routes[route].flow();
        ExPrecisionFlowNoise.Parameters parameters = flow.parameters();
        if (start >= parameters.octaves()) {
            return null;
        }
        return this.polynomials.computeIfAbsent(new PolynomialKey(route, start), key -> {
            BasisKey basisKey = new BasisKey(Double.doubleToRawLongBits(parameters.frequencyX().toDouble()),
                    Double.doubleToRawLongBits(parameters.frequencyY().toDouble()),
                    Double.doubleToRawLongBits(parameters.frequencyZ().toDouble()), start, parameters.octaves());
            return this.bases.computeIfAbsent(basisKey,
                    ignored -> Optional.ofNullable(FrozenPolynomial.WeightBasis.compile(parameters, start)))
                    .map(basis -> FrozenPolynomial.compile(flow, basis));
        }).orElse(null);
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
    private static boolean write(boolean[] decided, boolean[] solid, int x, int y, int z, Interval53.Interval value) {
        int index = (x << 8) | (y << 4) | z;
        if (decided[index]) {
            return false;
        }
        if (value.whollyPositive()) {
            decided[index] = true;
            solid[index] = true;
            return true;
        } else if (value.whollyAtOrBelow()) {
            decided[index] = true;
            solid[index] = false;
            return true;
        }
        return false;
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
