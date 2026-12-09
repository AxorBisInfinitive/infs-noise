package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import com.inf.noise.system.noise.overworld.Cwg.frozen.FreezePlan;
import com.inf.noise.util.math.dyadic.Dyadic;
import com.inf.noise.util.math.dyadic.Interval53;
import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;

import love.crysh.long2.ints.Int1024;

/**
 * 一个 tile 的锚点：每路冻结后缀的多项式在锚点处的值、梯度与泰勒余项。
 *
 * <p>
 * 块内任意角点的后缀值由一阶展开给出：{@code P(O + δ) = P(O) + ∇P(O)·δ + R_T}，{@code |δ| <= size}，所以每个角点
 * 只需三次乘加，不再逐阶跑噪声。
 *
 * <p>
 * 余项按方案文档第 3.1 节，逐轴取更紧的上界：设单项指数 {@code m}、半径 {@code R = size}，则
 *
 * <pre>
 * |R_T| <= (R^2 / 2) · Σ_m |c_m| · [ Σ_i m_i(m_i-1) M_i^(m_i-2) Π_{j!=i} M_j^(m_j)
 *                                 + Σ_{i!=j} m_i m_j M_i^(m_i-1) M_j^(m_j-1) Π_{k!=i,j} M_k^(m_k) ]
 * </pre>
 *
 * 方括号里的和就是该单项 {@code d(d-1) C_d M^(d-2)} 的逐轴版，{@code M_i = |O_i| + size}。文档给的单一 {@code M}
 * 版本是它的上界，所以这里只会更紧。
 *
 * <p>
 * 不可变：所有字段在构造时定下，缓存由调用方按配置持有。文档要求缓存键含维度与配置身份，所以本类不再自带静态表。
 */
final class TileAnchor {

    /** 一档默认边长。一个 tile 覆盖 16³ 个段。 */
    static final int TILE = 256;

    /** 按 (路, 起点) 取多项式。返回 null 表示该路没有可用的冻结后缀。 */
    @FunctionalInterface
    interface PolynomialSource {

        FrozenPolynomial of(int route, int start);
    }

    /**
     * 每路一份。{@code polynomial} 为 null 表示该路没有冻结后缀，区间由原前缀给出。
     *
     * <p>
     * {@code envelope} 是该路冻结后缀的绝对包络 {@code Σ Q_k}，给参考表达式树自身的舍入余量用：那份误差与
     * {@code 2^-1240 A} 成正比，{@code A} 是后缀的绝对项和。它与端点的相对松弛不是一回事：相消时端点远小于
     * {@code A}，相对松弛盖不住这一项。
     */
    record Route(FrozenPolynomial polynomial, Interval53.Interval value, Interval53.Interval[] gradient,
            Interval53.End remainder, Interval53.End envelope) {
    }

    private final Route[] routes;

    private final FreezePlan plan;

    private final Int1024 originX;

    private final Int1024 originY;

    private final Int1024 originZ;

    private final int size;

    private TileAnchor(Route[] routes, FreezePlan plan, Int1024 originX, Int1024 originY, Int1024 originZ,
            int size) {
        this.routes = routes;
        this.plan = plan;
        this.originX = originX;
        this.originY = originY;
        this.originZ = originZ;
        this.size = size;
    }

    Route route(int index) {
        return this.routes[index];
    }

    /** 该路的后缀起点，等于阶数表示整路无冻结后缀。 */
    int start(int route) {
        return this.plan.start(route);
    }

    int size() {
        return this.size;
    }

    Int1024 originX() {
        return this.originX;
    }

    Int1024 originY() {
        return this.originY;
    }

    Int1024 originZ() {
        return this.originZ;
    }

    /**
     * 建一个块的锚点。
     *
     * <p>
     * 某一路没有冻结后缀时不再整体放弃：那一路的 {@code polynomial} 留 null，角点区间由原前缀区间给出，与方案文档
     * 第 3.3 节「全部未冻结时直接使用原前缀区间」一致。
     */
    static TileAnchor build(ExPrecisionCwgNoise[] noises, Int1024 originX, Int1024 originY, Int1024 originZ,
            int size, PolynomialSource source) {
        FreezePlan plan = FreezePlan.of(noises, originX, originY, originZ, size);
        Int1024 highX = originX.add(Int1024.of((long) size));
        Int1024 highY = originY.add(Int1024.of((long) size));
        Int1024 highZ = originZ.add(Int1024.of((long) size));
        // 锚点越界说明块跨过了 Int1024 的端点，整块退回，坐标会在别处回绕。
        if (highX.compareTo(originX) < 0 || highY.compareTo(originY) < 0 || highZ.compareTo(originZ) < 0) {
            return null;
        }
        Dyadic x = FrozenPolynomial.dyadicOf(originX);
        Dyadic y = FrozenPolynomial.dyadicOf(originY);
        Dyadic z = FrozenPolynomial.dyadicOf(originZ);
        Route[] routes = new Route[noises.length];
        for (int route = 0; route < noises.length; route++) {
            int start = plan.start(route);
            FrozenPolynomial polynomial = source.of(route, start);
            // 计划冻结的后缀被编译拒绝时整块作废。没有多项式补这一段后缀，而前缀仍会被冻结起点截断，剩下的区间
            // 只包住前缀，包络乘 2^-1240 只是舍入余量，包不住被省掉的整个后缀。返回 null 让采样器走会话路径。
            if (polynomial == null && start < noises[route].flow().parameters().octaves()) {
                return null;
            }
            // 没有冻结后缀时整条链都算未揭晓，包络要从第零阶起算。
            int envelopeStart = polynomial == null ? 0 : start;
            Interval53.End envelope = Interval53.of(
                    envelope(noises[route], originX, originY, originZ, size, envelopeStart), true);
            if (polynomial == null) {
                routes[route] = new Route(null, Interval53.point(0L),
                        new Interval53.Interval[] { Interval53.point(0L), Interval53.point(0L),
                                Interval53.point(0L) },
                        Interval53.End.ZERO, envelope);
                continue;
            }
            Dyadic[] evaluated = new Dyadic[4];
            polynomial.evaluateWithGradient(x, y, z, evaluated);
            Interval53.Interval[] gradient = new Interval53.Interval[3];
            for (int axis = 0; axis < 3; axis++) {
                gradient[axis] = Interval53.point(evaluated[axis + 1]);
            }
            routes[route] = new Route(polynomial, Interval53.point(evaluated[0]), gradient,
                    Interval53.of(remainder(polynomial, originX, originY, originZ, size), true), envelope);
        }
        return new TileAnchor(routes, plan, originX, originY, originZ, size);
    }

    /** 泰勒余项的上界，逐轴取 {@code M_i = |O_i| + size}，外层再乘 {@code R^2 / 2}。 */
    private static Dyadic remainder(FrozenPolynomial polynomial, Int1024 originX, Int1024 originY, Int1024 originZ,
            int size) {
        Dyadic[] magnitude = { FrozenPolynomial.dyadicOf(originX).abs().add(Dyadic.of(size)),
                FrozenPolynomial.dyadicOf(originY).abs().add(Dyadic.of(size)),
                FrozenPolynomial.dyadicOf(originZ).abs().add(Dyadic.of(size)) };
        Dyadic total = Dyadic.ZERO;
        for (int term = 0; term < polynomial.terms(); term++) {
            int[] powers = { polynomial.exponent(term, 0), polynomial.exponent(term, 1),
                    polynomial.exponent(term, 2) };
            Dyadic curvature = curvature(powers, magnitude);
            if (!curvature.isZero()) {
                total = total.add(polynomial.coefficient(term).abs().multiply(curvature));
            }
        }
        return total.multiply(Dyadic.of((long) size * size)).multiply(Dyadic.powerOfTwo(-1));
    }

    /**
     * 该单项二阶余项的曲率因子：{@code Σ_i m_i(m_i-1) M_i^(m_i-2) ...} 加 {@code Σ_{i!=j} m_i m_j ...}。
     *
     * <p>
     * 前一项是 Hessian 的对角，后一项是非对角。同一个单项里两者各出现一次，合起来就是文档里的
     * {@code d(d-1) M^(d-2)}，只是每轴用自己的 {@code M_i}。
     */
    private static Dyadic curvature(int[] powers, Dyadic[] magnitude) {
        Dyadic sum = Dyadic.ZERO;
        for (int axis = 0; axis < 3; axis++) {
            if (powers[axis] < 2) {
                continue;
            }
            Dyadic term = Dyadic.of((long) powers[axis] * (powers[axis] - 1));
            for (int other = 0; other < 3; other++) {
                term = term.multiply(powerOf(magnitude[other], powers[other] - (other == axis ? 2 : 0)));
            }
            sum = sum.add(term);
        }
        for (int first = 0; first < 3; first++) {
            for (int second = 0; second < 3; second++) {
                if (first == second || powers[first] < 1 || powers[second] < 1) {
                    continue;
                }
                Dyadic term = Dyadic.of((long) powers[first] * powers[second]);
                for (int other = 0; other < 3; other++) {
                    int power = powers[other] - (other == first || other == second ? 1 : 0);
                    term = term.multiply(powerOf(magnitude[other], power));
                }
                sum = sum.add(term);
            }
        }
        return sum;
    }

    private static Dyadic powerOf(Dyadic base, int power) {
        Dyadic out = Dyadic.ONE;
        for (int index = 0; index < power; index++) {
            out = out.multiply(base);
        }
        return out;
    }

    /**
     * 该路冻结后缀的绝对包络 {@code Σ_{k>=start} Q_k}。
     *
     * <p>
     * 与 {@code ExPrecisionFlowProfile} 的 {@code Q} 同式，但不需要缩放后的坐标：冻结尾缀上的每阶三轴都越界，所以
     * 每轴的 {@code D} 只由「坐标位长 + 频率指数 + 阶号」三个整数指数相加得到，落不进 int32 那一支。
     */
    private static Dyadic envelope(ExPrecisionCwgNoise noise, Int1024 originX, Int1024 originY, Int1024 originZ,
            int size, int start) {
        ExPrecisionFlowNoise.Parameters parameters = noise.flow().parameters();
        int octaves = parameters.octaves();
        if (start >= octaves) {
            return Dyadic.ZERO;
        }
        boolean withoutVertical = parameters.frequencyY().isZero();
        ExPrecisionCwgNoise.AxisBits frequencyBits = noise.frequencyBits();
        int bitsX = coordinateBits(originX, size);
        int bitsY = withoutVertical ? 0 : coordinateBits(originY, size);
        int bitsZ = coordinateBits(originZ, size);
        Dyadic total = Dyadic.ZERO;
        for (int octave = start; octave < octaves; octave++) {
            int logX = log2D(bitsX + frequencyBits.x() + octave);
            int logY = withoutVertical ? 0 : log2D(bitsY + frequencyBits.y() + octave);
            int logZ = log2D(bitsZ + frequencyBits.z() + octave);
            int exponent = axisTerm(logX) + axisTerm(logY) + axisTerm(logZ);
            int maxLogD = Math.max(logX, Math.max(logY, logZ));
            total = total.add(Dyadic.powerOfTwo(exponent + maxLogD + 3 - octave));
        }
        return total;
    }

    /** 块在该轴上的坐标幅值位长上界：{@code max(|O|, |O + size|) < 2^bits}。 */
    private static int coordinateBits(Int1024 origin, int size) {
        Int1024 high = origin.add(Int1024.of((long) size));
        return Math.max(magnitudeBits(origin), magnitudeBits(high));
    }

    private static int magnitudeBits(Int1024 value) {
        Int1024 magnitude = Int1024.abs(value);
        return magnitude.isNegative() ? 1024 : Math.min(1024, magnitude.bitLength());
    }

    /** 该轴的 {@code log2(D)}：越界时 {@code max(bits,31)+1}。 */
    private static int log2D(int bits) {
        return Math.max(bits, 31) + 1;
    }

    /** 该轴的 {@code log2(2W)}：{@code logD} 为 0 时是 int32 内那一支。 */
    private static int axisTerm(int logD) {
        return logD == 0 ? 3 : 5 + 3 * logD;
    }
}
