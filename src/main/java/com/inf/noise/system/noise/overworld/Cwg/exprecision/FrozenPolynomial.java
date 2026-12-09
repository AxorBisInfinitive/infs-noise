package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import com.inf.noise.util.math.dyadic.Dyadic;
import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;

import love.crysh.long2.ints.Int1024;

/**
 * 冻结后缀的稀疏 dyadic 多项式：{@code P(x) = Σ c_m x^m}。
 *
 * <p>
 * 推导见方案文档第 2 节。冻结之后每阶的格点索引固定，角点梯度成为常数，一轴混合可写成
 * {@code (1-s)a + s b = a + s(b-a)}，于是每阶的乘二后 coherent 是
 *
 * <pre>
 * G(x) = 1 + Σ_{角点 b} (∏_i w_i(b_i)) · (Σ_i g_i (f_i 2^k x_i - i_i))
 * </pre>
 *
 * 其中 {@code s_i = a_i^2(3 - 2 a_i)}、{@code a_i = f_i 2^k x_i - MAX}，{@code w_i(0) = 1 - s_i}、
 * {@code w_i(1) = s_i}。按振幅 {@code 2^-k} 把高阶后缀相加，系数与块位置无关，所以按 (频率, 起点) 编译一次即可。
 *
 * <p>
 * 系数全是 dyadic：频率取 double 的原始位模式，坐标因子是 2 的幂，{@code MAX} 是整数。所以多项式本身的求值是精确的，
 * 误差只剩泰勒余项与参考表达式树自身的舍入。
 *
 * <p>
 * 项数与次数的上限按方案文档取：三维 112 项、总次数 10，二维 24 项、总次数 7。超限即拒绝编译，退回原路径。
 *
 * <p>
 * 与种子无关的部分拆在 {@link WeightBasis} 里：权重乘积只由频率、阶数与坐标缩放决定，所以频率相同的两路可以共用一份
 * 基底，各自只保留种子导出的仿射项。
 *
 * <p>
 * 不可变；编译结果按 (路, 起点) 缓存复用。
 */
final class FrozenPolynomial {

    /** 每轴最高次数：三次权重乘一次仿射。 */
    static final int MAX_DEGREE = 4;

    /** 三维的项数与总次数上限，按方案文档。 */
    private static final int MAX_TERMS_3D = 112;

    private static final int MAX_TOTAL_DEGREE_3D = 10;

    /** 二维的项数与总次数上限，按方案文档。 */
    private static final int MAX_TERMS_2D = 24;

    private static final int MAX_TOTAL_DEGREE_2D = 7;

    /**
     * 单个系数的位长上限。
     *
     * <p>
     * 系数的量级来自 {@code MAX^3} 与 {@code (f 2^k)^3}：{@code k} 最多 30、频率指数最多 1023，所以正常情况下到不了
     * 三千位。给一个远高于此、又远低于 1280 位定点预算的上限，把病态参数挡在编译期。
     */
    private static final int MAX_COEFFICIENT_BITS = 8192;

    /** 打包位数，每轴四位。 */
    private static final int FIELD = 4;

    private static final int MASK = (1 << FIELD) - 1;

    private final int[] keys;

    private final Dyadic[] coefficients;

    private FrozenPolynomial(int[] keys, Dyadic[] coefficients) {
        this.keys = keys;
        this.coefficients = coefficients;
    }

    int terms() {
        return this.keys.length;
    }

    /** 第 {@code term} 项在 {@code axis} 轴上的次数。 */
    int exponent(int term, int axis) {
        return this.keys[term] >>> ((2 - axis) * FIELD) & MASK;
    }

    /** 第 {@code term} 项的系数。 */
    Dyadic coefficient(int term) {
        return this.coefficients[term];
    }

    /** 该点的值。 */
    Dyadic evaluate(Dyadic x, Dyadic y, Dyadic z) {
        Dyadic[] px = powers(x);
        Dyadic[] py = powers(y);
        Dyadic[] pz = powers(z);
        Dyadic sum = Dyadic.ZERO;
        for (int index = 0; index < this.keys.length; index++) {
            int key = this.keys[index];
            sum = sum.add(this.coefficients[index].multiply(px[key >>> 8 & MASK]).multiply(py[key >>> 4 & MASK])
                    .multiply(pz[key & MASK]));
        }
        return sum;
    }

    /** 该点的值与三个偏导，{@code out[0]} 是值，{@code out[1..3]} 依次对 x、y、z。 */
    void evaluateWithGradient(Dyadic x, Dyadic y, Dyadic z, Dyadic[] out) {
        Dyadic[] px = powers(x);
        Dyadic[] py = powers(y);
        Dyadic[] pz = powers(z);
        Dyadic value = Dyadic.ZERO;
        Dyadic dx = Dyadic.ZERO;
        Dyadic dy = Dyadic.ZERO;
        Dyadic dz = Dyadic.ZERO;
        for (int index = 0; index < this.keys.length; index++) {
            int key = this.keys[index];
            int ex = key >>> 8 & MASK;
            int ey = key >>> 4 & MASK;
            int ez = key & MASK;
            Dyadic coefficient = this.coefficients[index];
            Dyadic term = coefficient.multiply(px[ex]).multiply(py[ey]).multiply(pz[ez]);
            value = value.add(term);
            if (ex > 0) {
                dx = dx.add(coefficient.multiply(ex).multiply(px[ex - 1]).multiply(py[ey]).multiply(pz[ez]));
            }
            if (ey > 0) {
                dy = dy.add(coefficient.multiply(ey).multiply(px[ex]).multiply(py[ey - 1]).multiply(pz[ez]));
            }
            if (ez > 0) {
                dz = dz.add(coefficient.multiply(ez).multiply(px[ex]).multiply(py[ey]).multiply(pz[ez - 1]));
            }
        }
        out[0] = value;
        out[1] = dx;
        out[2] = dy;
        out[3] = dz;
    }

    /**
     * 与种子无关的展开基底：每阶的缩放、每轴的三次权重，以及角点组合的权重乘积。
     *
     * <p>
     * 三者都只由频率、阶数与 {@code MAX} 决定。频率相同的两路共用一份，各自只按自己的种子取梯度。
     */
    static final class WeightBasis {

        /** 一阶的基底。{@code products} 的下标是角点组合号，值是该组合的权重乘积。 */
        record Octave(Dyadic[] scale, List<Map<Integer, Dyadic>> products) {
        }

        private final int start;

        private final int octaves;

        private final int[] active;

        private final int combinations;

        private final Octave[] list;

        private WeightBasis(int start, int octaves, int[] active, int combinations, Octave[] list) {
            this.start = start;
            this.octaves = octaves;
            this.active = active;
            this.combinations = combinations;
            this.list = list;
        }

        int start() {
            return this.start;
        }

        int octaves() {
            return this.octaves;
        }

        int[] active() {
            return this.active;
        }

        int combinations() {
            return this.combinations;
        }

        Octave octave(int index) {
            return this.list[index];
        }

        int length() {
            return this.list.length;
        }

        /** 按频率参数与起点铺基底。 */
        static WeightBasis compile(ExPrecisionFlowNoise.Parameters parameters, int start) {
            int octaves = parameters.octaves();
            boolean withoutVertical = parameters.frequencyY().isZero();
            int[] active = withoutVertical ? new int[] { 0, 2 } : new int[] { 0, 1, 2 };
            Dyadic[] frequency = { dyadicOf(parameters.frequencyX().toDouble()),
                    dyadicOf(parameters.frequencyY().toDouble()), dyadicOf(parameters.frequencyZ().toDouble()) };
            Dyadic max = Dyadic.of(Integer.MAX_VALUE);
            int combinations = 1 << active.length;
            int length = Math.max(0, octaves - start);
            Octave[] list = new Octave[length];
            for (int index = 0; index < length; index++) {
                int octave = start + index;
                Dyadic[] scale = new Dyadic[3];
                Dyadic[][] weight = new Dyadic[3][];
                for (int axis = 0; axis < 3; axis++) {
                    if (!isActive(active, axis)) {
                        scale[axis] = Dyadic.ZERO;
                        weight[axis] = new Dyadic[] { Dyadic.ONE };
                        continue;
                    }
                    scale[axis] = frequency[axis].multiply(Dyadic.powerOfTwo(octave));
                    weight[axis] = sCurve(scale[axis], max);
                }
                List<Map<Integer, Dyadic>> products = new ArrayList<>(combinations);
                for (int combination = 0; combination < combinations; combination++) {
                    Map<Integer, Dyadic> product = new HashMap<>();
                    product.put(0, Dyadic.ONE);
                    for (int slot = 0; slot < active.length; slot++) {
                        int axis = active[slot];
                        boolean upper = (combination >>> slot & 1) != 0;
                        Dyadic[] factor = upper ? weight[axis] : complement(weight[axis]);
                        product = multiply(product, factor, axis);
                        if (product == null) {
                            // 每轴最多三次权重，达不到四次，走不到这里；万一到了就整路拒绝。
                            return null;
                        }
                    }
                    products.add(product);
                }
                list[index] = new Octave(scale, products);
            }
            return new WeightBasis(start, octaves, active, combinations, list);
        }
    }

    /**
     * 按一份基底编译某一路从基底起点起的后缀。
     *
     * @return 多项式，或 {@code null} 表示项数、次数或系数位长超限
     */
    static FrozenPolynomial compile(ExPrecisionFlowNoise noise, WeightBasis basis) {
        int start = basis.start();
        int octaves = basis.octaves();
        if (start >= octaves) {
            return null;
        }
        int[] active = basis.active();
        int seed = noise.parameters().seed();
        Map<Integer, Dyadic> sum = new HashMap<>();
        for (int index = 0; index < basis.length(); index++) {
            int octave = start + index;
            Dyadic amplitude = Dyadic.powerOfTwo(-octave);
            WeightBasis.Octave weights = basis.octave(index);
            for (int combination = 0; combination < basis.combinations(); combination++) {
                int[] lattice = new int[3];
                for (int slot = 0; slot < active.length; slot++) {
                    boolean upper = (combination >>> slot & 1) != 0;
                    lattice[active[slot]] = upper ? Integer.MIN_VALUE : Integer.MAX_VALUE;
                }
                int[] gradients = noise.doubledGradients(seed + octave, lattice[0], lattice[1], lattice[2]);
                Dyadic constant = Dyadic.ZERO;
                for (int slot = 0; slot < active.length; slot++) {
                    int axis = active[slot];
                    constant = constant.subtract(Dyadic.of((long) gradients[axis]).multiply((long) lattice[axis]));
                }
                for (Map.Entry<Integer, Dyadic> entry : weights.products().get(combination).entrySet()) {
                    int key = entry.getKey();
                    Dyadic base = entry.getValue().multiply(constant).multiply(amplitude);
                    if (!base.isZero()) {
                        sum.merge(key, base, Dyadic::add);
                    }
                    for (int slot = 0; slot < active.length; slot++) {
                        int axis = active[slot];
                        if (gradients[axis] == 0) {
                            continue;
                        }
                        Dyadic slope = weights.scale()[axis].multiply((long) gradients[axis]).multiply(amplitude);
                        int shifted = raise(key, axis);
                        if (shifted < 0) {
                            return null;
                        }
                        sum.merge(shifted, entry.getValue().multiply(slope), Dyadic::add);
                    }
                }
            }
            sum.merge(0, amplitude, Dyadic::add);
        }
        boolean withoutVertical = active.length == 2;
        int maxTerms = withoutVertical ? MAX_TERMS_2D : MAX_TERMS_3D;
        int maxDegree = withoutVertical ? MAX_TOTAL_DEGREE_2D : MAX_TOTAL_DEGREE_3D;
        List<Integer> keys = new ArrayList<>();
        List<Dyadic> values = new ArrayList<>();
        for (Map.Entry<Integer, Dyadic> entry : sum.entrySet()) {
            if (entry.getValue().isZero()) {
                continue;
            }
            if (degree(entry.getKey()) > maxDegree) {
                return null;
            }
            keys.add(entry.getKey());
            values.add(entry.getValue());
        }
        if (keys.isEmpty() || keys.size() > maxTerms) {
            return null;
        }
        for (Dyadic coefficient : values) {
            if (coefficient.bitLength() > MAX_COEFFICIENT_BITS) {
                return null;
            }
        }
        int[] packed = new int[keys.size()];
        Dyadic[] coefficients = new Dyadic[keys.size()];
        for (int index = 0; index < packed.length; index++) {
            packed[index] = keys.get(index);
            coefficients[index] = values.get(index);
        }
        return new FrozenPolynomial(packed, coefficients);
    }

    /** {@code a = scale·x - MAX} 时 {@code s = a²(3 - 2a)} 的四个系数，升幂。 */
    private static Dyadic[] sCurve(Dyadic scale, Dyadic max) {
        Dyadic a0 = max.negate();
        Dyadic a0a0 = a0.multiply(a0);
        Dyadic a1a1 = scale.multiply(scale);
        Dyadic c0 = a0a0.multiply(3L).subtract(a0.multiply(a0a0).multiply(2L));
        Dyadic c1 = a0.multiply(scale).multiply(6L).subtract(a0a0.multiply(scale).multiply(6L));
        Dyadic c2 = a1a1.multiply(3L).subtract(a1a1.multiply(a0).multiply(6L));
        Dyadic c3 = a1a1.multiply(scale).multiply(2L).negate();
        return new Dyadic[] { c0, c1, c2, c3 };
    }

    /** {@code 1 - s} 的四个系数。 */
    private static Dyadic[] complement(Dyadic[] polynomial) {
        Dyadic[] out = new Dyadic[polynomial.length];
        out[0] = Dyadic.ONE.subtract(polynomial[0]);
        for (int index = 1; index < polynomial.length; index++) {
            out[index] = polynomial[index].negate();
        }
        return out;
    }

    /** 两个多项式相乘，{@code factor} 只含 {@code axis} 这一个变量。次数越界返回 null。 */
    private static Map<Integer, Dyadic> multiply(Map<Integer, Dyadic> polynomial, Dyadic[] factor, int axis) {
        Map<Integer, Dyadic> out = new HashMap<>();
        for (Map.Entry<Integer, Dyadic> entry : polynomial.entrySet()) {
            for (int power = 0; power < factor.length; power++) {
                if (factor[power].isZero()) {
                    continue;
                }
                int raised = entry.getKey();
                boolean usable = true;
                for (int step = 0; step < power; step++) {
                    raised = raise(raised, axis);
                    if (raised < 0) {
                        usable = false;
                        break;
                    }
                }
                if (!usable) {
                    continue;
                }
                out.merge(raised, entry.getValue().multiply(factor[power]), Dyadic::add);
            }
        }
        return out;
    }

    /** 该轴的次数加一；超过 {@link #MAX_DEGREE} 时返回 -1，由调用方放弃编译。 */
    private static int raise(int key, int axis) {
        int shift = (2 - axis) * FIELD;
        int power = key >>> shift & MASK;
        if (power >= MAX_DEGREE) {
            return -1;
        }
        return key + (1 << shift);
    }

    private static int degree(int key) {
        return (key >>> 8 & MASK) + (key >>> 4 & MASK) + (key & MASK);
    }

    private static boolean isActive(int[] active, int axis) {
        for (int candidate : active) {
            if (candidate == axis) {
                return true;
            }
        }
        return false;
    }

    private static Dyadic[] powers(Dyadic value) {
        Dyadic[] out = new Dyadic[MAX_DEGREE + 1];
        out[0] = Dyadic.ONE;
        for (int index = 1; index <= MAX_DEGREE; index++) {
            out[index] = out[index - 1].multiply(value);
        }
        return out;
    }

    /** double 的原始位模式还原为 dyadic，次正规数没有隐含位。 */
    static Dyadic dyadicOf(double value) {
        long bits = Double.doubleToRawLongBits(value);
        int biased = (int) (bits >>> 52 & 0x7FFL);
        long mantissa = bits & 0xFFFFFFFFFFFFFL;
        int exponent;
        if (biased == 0) {
            exponent = -1074;
        } else {
            mantissa |= 1L << 52;
            exponent = biased - 1075;
        }
        BigInteger numerator = BigInteger.valueOf(bits < 0L ? -mantissa : mantissa);
        return Dyadic.of(numerator, exponent);
    }

    /** 供外部把 1024 位坐标送进多项式。 */
    static Dyadic dyadicOf(Int1024 value) {
        return Dyadic.of(value);
    }
}
