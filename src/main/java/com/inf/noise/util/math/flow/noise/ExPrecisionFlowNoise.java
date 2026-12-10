package com.inf.noise.util.math.flow.noise;

import java.util.Objects;

import love.crysh.long2.binaries.binary1280.Binary1280;
import love.crysh.long2.ints.Int1024;

/**
 * 1280 位的 Flow Noise，与 {@link FlowNoise} 同算法、同运算顺序，只把坐标、权重与求值换成精确类型。
 *
 * <p>
 * 四处刻意的差别：
 *
 * <ul>
 * <li>坐标是 {@link Int1024}，一次也不经过 double。频率、八度缩放与折叠全在 1280 位里做。</li>
 * <li>格点索引仍是 int32，饱和与回绕原样保留。<b>这是本层的地貌语义，不是精度不足的副产物</b>：越过 int32 后
 * {@code x0} 冻结在两端、{@code x1} 回绕到另一端，插值权重离开 [0, 1]，Cwg 的穹顶由此产生。取消饱和，穹顶消失。</li>
 * <li>权重按 {@code u * u * (3 - 2 * u)} 原式算，不夹到 [0, 1]，也不改写成展开式。</li>
 * <li>梯度表、哈希常量与八度顺序照抄 double 版，逐位不变；穹顶平面的系数只由它们决定。</li>
 * </ul>
 *
 * <p>
 * <b>五处改写为了省掉 1280 位运算，其中四处逐位等价，一处数学相等。</b>
 *
 * <p>
 * 其一是梯度分量只有正负二分之一与零，所以把整个 {@code coherent} 乘二来做：梯度点积退化成带符号加减，公共的
 * 二分之一与 {@code gradientOffset} 在末尾一次折回。其二是 {@code 1 - t} 每轴只算一次，七次插值共用三个值。
 * 其三是竖直频率为零时走四角点版本，见 {@link #coherentWithoutVertical}。其四是同频率的两路噪声共用前奏，
 * 见 {@link #sampleShared}。这四处操作数与顺序都不变，末位也不变。其五是把每角点的偏移加法挪到末尾：插值权重
 * 构成 partition of unity，八项之和为一，所以「各角点加同一常数」等价于「结果加该常数」，只是舍入位置变了，
 * 末位可能不同。
 *
 * <p>
 * 三条曲线与七次插值都保持原式的两项分开乘再加，不用 {@code fma} 合成：{@code fma} 在 Long2 里的单价约是
 * {@code multiply} 的一又四分之三倍，把一次乘加拆成两次反而更便宜。
 *
 * <p>
 * 与 double 版唯一有意不同的地方在 {@link #fold}：double 版里 {@code 2.0 * n} 会先舍入，这里不会，所以在
 * {@code |n|} 上到 2^52 量级而 {@code foldCoordinates} 又为真时，两版结果不同。fold 关着时不受影响，而穹顶的前提
 * 正是 fold 关着。
 *
 * <p>
 * 值域：{@link Binary1280} 的 precision 是 1252 位、指数上界 2^27-1，所以在 {@link Int1024} 的整个坐标域里
 * {@code u^3} 都不会溢出。double 版在 {@code u} 约 1e103 处就已经得到无穷。
 *
 * <p>
 * 无状态：梯度表与参数构造后只读，实例可被多个填充任务共享。
 */
public final class ExPrecisionFlowNoise {

    /** 与 {@link FlowNoise#FOLD_LIMIT} 同值的 1280 位常量。 */
    private static final Binary1280 FOLD_LIMIT = Binary1280.of(FlowNoise.FOLD_LIMIT);

    private static final Binary1280 NEGATIVE_FOLD_LIMIT = FOLD_LIMIT.negate();

    private static final Binary1280 TWO = Binary1280.of(2.0);

    private static final Binary1280 THREE = Binary1280.of(3.0);

    private static final Binary1280 HALF = Binary1280.of(0.5);

    /** int32 两端，钳制判据用。 */
    private static final Int1024 INT32_MAX = Int1024.of((long) Integer.MAX_VALUE);

    private static final Int1024 INT32_MIN = Int1024.of((long) Integer.MIN_VALUE);

    /**
     * 统一管理噪声的数学参数，与 {@link FlowNoise.Parameters} 逐项对应，只把频率与三个缩放换成 1280 位。
     *
     * <p>{@code gradientScale} 必须是 1，见构造器。
     *
     * @param frequencyX      X 轴频率
     * @param frequencyY      Y 轴频率
     * @param frequencyZ      Z 轴频率
     * @param octaves         八度数
     * @param seed            32 位噪声种子
     * @param foldCoordinates 是否按 Flow Noise 的规则折叠坐标
     * @param persistence     每阶振幅乘数
     * @param lacunarity      每阶频率乘数
     * @param gradientScale   梯度点积的乘数，必须为 1
     * @param gradientOffset  梯度点积的偏移
     */
    public record Parameters(Binary1280 frequencyX, Binary1280 frequencyY, Binary1280 frequencyZ,
            int octaves, int seed, boolean foldCoordinates,
            Binary1280 persistence, Binary1280 lacunarity,
            Binary1280 gradientScale, Binary1280 gradientOffset) {
    }

    /** 256 行 × 4 个分量，与 {@link FlowNoise} 的梯度表同源同值。 */
    private final Binary1280[] gradients;

    /**
     * 梯度符号表，取值正一、负一、零。
     *
     * <p>梯度分量只有正负二分之一与零，乘二之后就是这三个整数。存成 int 之后每次点积只做带符号加减，不做乘法。
     */
    private final int[] signs;

    /** 乘二之后的梯度偏移，即 {@code gradientOffset * 2}。乘二是精确缩放，不引入舍入。 */
    private final Binary1280 doubledOffset;

    /**
     * 竖直频率是否为零。
     *
     * <p>为真时走 {@link #coherentWithoutVertical}：{@code ny} 恒为零，{@code y0} 恒为 -1、{@code y1} 恒为 0，
     * {@code sCurve3(1)} 恰为 1，于是 y0 那一排四个角点与两次竖直插值都不影响结果。
     */
    private final boolean noVerticalFrequency;

    private final Parameters parameters;

    public ExPrecisionFlowNoise(Binary1280[] gradients, Parameters parameters) {
        Objects.requireNonNull(gradients, "gradients");
        if (gradients.length != 256 * 4) {
            throw new IllegalArgumentException("gradients must contain 256 groups of 4 values");
        }
        this.parameters = Objects.requireNonNull(parameters, "parameters");
        if (parameters.octaves() < 1) {
            throw new IllegalArgumentException("octaves must be positive");
        }
        // 乘二的写法把 gradientScale 折进了符号，非一的缩放会得到另一组舍入，只能拒绝。
        if (parameters.gradientScale().compareTo(Binary1280.ONE) != 0) {
            throw new IllegalArgumentException("gradientScale must be 1, the doubled formulation folds it away");
        }
        this.gradients = gradients.clone();
        this.signs = farlands$signs(this.gradients);
        this.doubledOffset = parameters.gradientOffset().multiply(TWO);
        this.noVerticalFrequency = parameters.frequencyY().compareTo(Binary1280.ZERO) == 0;
    }

    /** 未归一化的多八度和，保持 {@code FlowNoise.sample} 的运算顺序，末位因偏移挪位可能不同。 */
    public Binary1280 sample(Int1024 x, Int1024 y, Int1024 z) {
        return this.sample(x, y, z, this.noVerticalFrequency);
    }

    /** 单路执行 {@link #sampleShared} 使用的三维前奏，包括竖直频率为零时的旧运算树。 */
    public Binary1280 sampleWithVerticalPrelude(Int1024 x, Int1024 y, Int1024 z) {
        return this.sample(x, y, z, false);
    }

    private Binary1280 sample(Int1024 x, Int1024 y, Int1024 z, boolean withoutVertical) {
        Binary1280 x1 = Binary1280.of(x).multiply(this.parameters.frequencyX());
        Binary1280 z1 = Binary1280.of(z).multiply(this.parameters.frequencyZ());
        Binary1280 y1 = withoutVertical ? Binary1280.ZERO
                : Binary1280.of(y).multiply(this.parameters.frequencyY());
        Binary1280 value = Binary1280.ZERO;
        Binary1280 persistence = Binary1280.ONE;
        Octave scratch = withoutVertical ? null : new Octave();
        for (int octave = 0; octave < this.parameters.octaves(); octave++) {
            Binary1280 nx = this.parameters.foldCoordinates() ? fold(x1) : x1;
            Binary1280 nz = this.parameters.foldCoordinates() ? fold(z1) : z1;
            int octaveSeed = this.parameters.seed() + octave;
            Binary1280 block;
            if (withoutVertical) {
                block = coherentWithoutVertical(nx, nz, octaveSeed);
            } else {
                Binary1280 ny = this.parameters.foldCoordinates() ? fold(y1) : y1;
                farlands$prelude(nx, ny, nz, scratch);
                block = this.farlands$body(scratch, octaveSeed);
            }
            value = value.add(block.multiply(persistence));
            x1 = x1.multiply(this.parameters.lacunarity());
            z1 = z1.multiply(this.parameters.lacunarity());
            y1 = y1.multiply(this.parameters.lacunarity());
            persistence = persistence.multiply(this.parameters.persistence());
        }
        // coherent 返回的是乘二后的值，这里一次折回。乘二分之一是精确缩放。
        return value.multiply(HALF);
    }

    /** 八度振幅几何级数之和。闭式取 {@link FlowNoise#maxValue}，保证常量与 double 版同值。 */
    public static Binary1280 maxValue(int octaves, double persistence) {
        return Binary1280.of(FlowNoise.maxValue(octaves, persistence));
    }

    /** 坐标折叠，与 {@link FlowNoise#fold} 同式。{@code remainder} 是截断余数，对应 Java 的 {@code %}。 */
    public static Binary1280 fold(Binary1280 n) {
        if (n.compareTo(FOLD_LIMIT) >= 0) {
            return TWO.multiply(n).remainder(FOLD_LIMIT).subtract(FOLD_LIMIT);
        }
        if (n.compareTo(NEGATIVE_FOLD_LIMIT) <= 0) {
            return TWO.multiply(n).remainder(FOLD_LIMIT).add(FOLD_LIMIT);
        }
        return n;
    }

    /** 两路噪声的参数是否只差一个种子：频率、阶数、折叠、persistence、lacunarity 全同。 */
    public boolean sharesPreludeWith(ExPrecisionFlowNoise other) {
        Parameters left = this.parameters;
        Parameters right = other.parameters;
        return left.frequencyX().equals(right.frequencyX()) && left.frequencyY().equals(right.frequencyY())
                && left.frequencyZ().equals(right.frequencyZ()) && left.octaves() == right.octaves()
                && left.foldCoordinates() == right.foldCoordinates()
                && left.persistence().equals(right.persistence())
                && left.lacunarity().equals(right.lacunarity());
    }

    /** 本实例的参数，供外部比较两路噪声能否共用前奏。 */
    public Parameters parameters() {
        return this.parameters;
    }

    /**
     * 单独一阶的乘二后 body，供渐进会话按阶取用。
     *
     * <p>
     * {@code scaled} 必须是该阶已经乘过频率与 {@code lacunarity} 的坐标，并按需折叠好；三个分量顺序是 x、y、z。
     * 竖直频率为零时走四角点版本，与 {@link #sample} 同一判据。
     *
     * <p>
     * 返回值含 {@code doubledOffset}，收尾的 {@code *0.5} 由调用方在整段和上做一次，与 {@link #sample} 同一口径。
     * 因此调用方得到的 {@code T[k]} 是 {@code body * 2^-k}，与源码的 {@code block * persistence} 逐位相同。
     */
    public Binary1280 octaveBodyFor(Binary1280[] scaled, int octave) {
        return octaveBodyFor(scaled, octave, null);
    }

    /**
     * 同上，前奏写进调用方给的 {@code scratch}，省掉每阶一个持有对象。
     *
     * <p>{@code scratch} 为 null 时临时新建一个。同一个 {@code scratch} 不得跨线程共享，也不得在 {@link #sample} 或
     * {@link #sampleShared} 的循环里复用别人的那一份。
     */
    public Binary1280 octaveBodyFor(Binary1280[] scaled, int octave, Octave scratch) {
        int octaveSeed = this.parameters.seed() + octave;
        if (this.noVerticalFrequency) {
            return this.coherentWithoutVertical(scaled[0], scaled[2], octaveSeed);
        }
        Octave target = scratch != null ? scratch : new Octave();
        farlands$prelude(scaled[0], scaled[1], scaled[2], target);
        return this.farlands$body(target, octaveSeed);
    }

    /**
     * 两路同参数、异种子噪声的同一阶，前奏只算一次。
     *
     * <p>调用方必须先确认 {@link #sharesPreludeWith} 成立，且两路竖直频率都不为零：四角点路径没有共用前奏，这里不做
     * 分支，直接各自求值。返回 {@code {left, right}}，顺序与实参一致。
     */
    public static Binary1280[] octaveBodiesFor(ExPrecisionFlowNoise left, ExPrecisionFlowNoise right,
            Binary1280[] scaled, int octave, Octave scratch) {
        if (left.noVerticalFrequency || right.noVerticalFrequency) {
            return new Binary1280[] { left.octaveBodyFor(scaled, octave, scratch),
                    right.octaveBodyFor(scaled, octave, scratch) };
        }
        Octave target = scratch != null ? scratch : new Octave();
        farlands$prelude(scaled[0], scaled[1], scaled[2], target);
        return new Binary1280[] { left.farlands$body(target, left.parameters.seed() + octave),
                right.farlands$body(target, right.parameters.seed() + octave) };
    }

    /** 同一缩放后轴坐标在任意角点使用的前奏。 */
    public record AxisSample(int lo, int hi, Binary1280 u0, Binary1280 u1,
            Binary1280 weight, Binary1280 complement) {
    }

    public static AxisSample prepareAxis(Binary1280 scaled) {
        int lo = farlands$lattice(scaled);
        int hi = lo + 1;
        Binary1280 u0 = scaled.subtract(Binary1280.of((long) lo));
        Binary1280 u1 = scaled.subtract(Binary1280.of((long) hi));
        Binary1280 weight = farlands$sCurve3(u0);
        return new AxisSample(lo, hi, u0, u1, weight, Binary1280.ONE.subtract(weight));
    }

    /** 用段内已缓存的前奏执行同一个八度 body。竖直频率为 +0 时 y 不使用。 */
    public Binary1280 octaveBodyFor(AxisSample x, AxisSample y, AxisSample z, int octave, Octave scratch) {
        int seed = this.parameters.seed() + octave;
        if (this.noVerticalFrequency) {
            return this.bodyWithoutVertical(x, z, seed);
        }
        scratch.load(x, y, z);
        return this.farlands$body(scratch, seed);
    }

    /** 两路异种子、同前奏参数的求值。 */
    public static Binary1280[] octaveBodiesFor(ExPrecisionFlowNoise left, ExPrecisionFlowNoise right,
            AxisSample x, AxisSample y, AxisSample z, int octave, Octave scratch) {
        if (left.noVerticalFrequency || right.noVerticalFrequency) {
            return new Binary1280[] { left.octaveBodyFor(x, y, z, octave, scratch),
                    right.octaveBodyFor(x, y, z, octave, scratch) };
        }
        scratch.load(x, y, z);
        return new Binary1280[] { left.farlands$body(scratch, left.parameters.seed() + octave),
                right.farlands$body(scratch, right.parameters.seed() + octave) };
    }

    /**
     * 一阶的前奏：与种子无关，只由缩放后的坐标决定。
     *
     * <p>做成可变持有对象而不是 record，是为了在八度循环里复用一个实例，不每阶分配。字段由 {@link #farlands$prelude}
     * 写全，{@link #farlands$body} 只读，所以持有者只需保存引用，不需要碰任何字段。
     */
    public static final class Octave {

        int x0;
        int x1;
        int y0;
        int y1;
        int z0;
        int z1;
        Binary1280 ux0;
        Binary1280 ux1;
        Binary1280 uy0;
        Binary1280 uy1;
        Binary1280 uz0;
        Binary1280 uz1;
        Binary1280 xs;
        Binary1280 ys;
        Binary1280 zs;
        Binary1280 ox;
        Binary1280 oy;
        Binary1280 oz;

        private void load(AxisSample x, AxisSample y, AxisSample z) {
            this.x0 = x.lo();
            this.x1 = x.hi();
            this.y0 = y.lo();
            this.y1 = y.hi();
            this.z0 = z.lo();
            this.z1 = z.hi();
            this.ux0 = x.u0();
            this.ux1 = x.u1();
            this.uy0 = y.u0();
            this.uy1 = y.u1();
            this.uz0 = z.u0();
            this.uz1 = z.u1();
            this.xs = x.weight();
            this.ys = y.weight();
            this.zs = z.weight();
            this.ox = x.complement();
            this.oy = y.complement();
            this.oz = z.complement();
        }
    }

    /** 算一阶的前奏：格点、{@code u}、权重与 {@code 1 - t}。两路同频噪声可以共用这一份。 */
    private static void farlands$prelude(Binary1280 x, Binary1280 y, Binary1280 z, Octave out) {
        out.x0 = farlands$lattice(x);
        out.y0 = farlands$lattice(y);
        out.z0 = farlands$lattice(z);
        out.x1 = out.x0 + 1;
        out.y1 = out.y0 + 1;
        out.z1 = out.z0 + 1;

        out.ux0 = x.subtract(Binary1280.of((long) out.x0));
        out.ux1 = x.subtract(Binary1280.of((long) out.x1));
        out.uy0 = y.subtract(Binary1280.of((long) out.y0));
        out.uy1 = y.subtract(Binary1280.of((long) out.y1));
        out.uz0 = z.subtract(Binary1280.of((long) out.z0));
        out.uz1 = z.subtract(Binary1280.of((long) out.z1));

        out.xs = farlands$sCurve3(out.ux0);
        out.ys = farlands$sCurve3(out.uy0);
        out.zs = farlands$sCurve3(out.uz0);
        out.ox = Binary1280.ONE.subtract(out.xs);
        out.oy = Binary1280.ONE.subtract(out.ys);
        out.oz = Binary1280.ONE.subtract(out.zs);
    }

    /** 用一份前奏算一阶的八角点混合，返回真值的两倍。 */
    private Binary1280 farlands$body(Octave o, int seed) {
        Binary1280 n0 = this.doubledGradient(o.ux0, o.uy0, o.uz0, o.x0, o.y0, o.z0, seed);
        Binary1280 n1 = this.doubledGradient(o.ux1, o.uy0, o.uz0, o.x1, o.y0, o.z0, seed);
        Binary1280 ix0 = farlands$lerp(n0, n1, o.xs, o.ox);
        n0 = this.doubledGradient(o.ux0, o.uy1, o.uz0, o.x0, o.y1, o.z0, seed);
        n1 = this.doubledGradient(o.ux1, o.uy1, o.uz0, o.x1, o.y1, o.z0, seed);
        Binary1280 ix1 = farlands$lerp(n0, n1, o.xs, o.ox);
        Binary1280 iy0 = farlands$lerp(ix0, ix1, o.ys, o.oy);
        n0 = this.doubledGradient(o.ux0, o.uy0, o.uz1, o.x0, o.y0, o.z1, seed);
        n1 = this.doubledGradient(o.ux1, o.uy0, o.uz1, o.x1, o.y0, o.z1, seed);
        ix0 = farlands$lerp(n0, n1, o.xs, o.ox);
        n0 = this.doubledGradient(o.ux0, o.uy1, o.uz1, o.x0, o.y1, o.z1, seed);
        n1 = this.doubledGradient(o.ux1, o.uy1, o.uz1, o.x1, o.y1, o.z1, seed);
        ix1 = farlands$lerp(n0, n1, o.xs, o.ox);
        Binary1280 iy1 = farlands$lerp(ix0, ix1, o.ys, o.oy);
        return farlands$lerp(iy0, iy1, o.zs, o.oz).add(this.doubledOffset);
    }

    /**
     * 两路同参数、异种子的噪声共用前奏地求值，返回 {@code {left, right}} 的原始和。
     *
     * <p>
     * 若两者参数并不只差一个种子，退回各自独立求值：这一层不做假设，判据在 {@link #sharesPreludeWith}。调用方也可以
     * 先判一次再决定走不走这条路，避免每次重新比较。
     *
     * <p>
     * 前奏在 low 与 high 上逐位相同，因为频率与阶数一致；前奏含格点、{@code u} 与权重。只有梯度哈希随种子不同。这一条
     * 省掉 16 个八度的前奏计算。
     */
    public static Binary1280[] sampleShared(ExPrecisionFlowNoise left, ExPrecisionFlowNoise right,
            Int1024 x, Int1024 y, Int1024 z) {
        if (!left.sharesPreludeWith(right)) {
            return new Binary1280[] { left.sample(x, y, z), right.sample(x, y, z) };
        }
        Parameters parameters = left.parameters;
        boolean foldCoordinates = parameters.foldCoordinates();
        Binary1280 x1 = Binary1280.of(x).multiply(parameters.frequencyX());
        Binary1280 y1 = Binary1280.of(y).multiply(parameters.frequencyY());
        Binary1280 z1 = Binary1280.of(z).multiply(parameters.frequencyZ());
        Binary1280 leftValue = Binary1280.ZERO;
        Binary1280 rightValue = Binary1280.ZERO;
        Binary1280 persistence = Binary1280.ONE;
        Octave octave = new Octave();
        for (int k = 0; k < parameters.octaves(); k++) {
            farlands$prelude(foldCoordinates ? fold(x1) : x1, foldCoordinates ? fold(y1) : y1,
                    foldCoordinates ? fold(z1) : z1, octave);
            leftValue = leftValue.add(left.farlands$body(octave, parameters.seed() + k).multiply(persistence));
            rightValue = rightValue.add(right.farlands$body(octave, right.parameters.seed() + k)
                    .multiply(persistence));
            x1 = x1.multiply(parameters.lacunarity());
            y1 = y1.multiply(parameters.lacunarity());
            z1 = z1.multiply(parameters.lacunarity());
            persistence = persistence.multiply(parameters.persistence());
        }
        return new Binary1280[] { leftValue.multiply(HALF), rightValue.multiply(HALF) };
    }

    /**
     * 该角点在乘二形式下的梯度分量，取值正一、负一与零。
     *
     * <p>
     * 供多项式编译按角点取常数项：冻结之后格点索引固定，梯度只由种子与格点索引定，与坐标无关。哈希与
     * {@link #doubledGradient} 同式。
     */
    public int[] doubledGradients(int seed, int ix, int iy, int iz) {
        int base = farlands$hashIndex(ix, iy, iz, seed);
        return new int[] { this.signs[base], this.signs[base + 1], this.signs[base + 2] };
    }

    /** 三个梯度符号各占两位，供批求值读同一张表。 */
    public int packedGradient(int seed, int ix, int iy, int iz) {
        int base = farlands$hashIndex(ix, iy, iz, seed);
        return (this.signs[base] & 3) | ((this.signs[base + 1] & 3) << 2)
                | ((this.signs[base + 2] & 3) << 4);
    }

    /** X 层各边已按参考舍入，继续执行 Y、Z 和偏移。竖直为零时只用 x00 和 x01。 */
    public Binary1280 finishXLayer(Binary1280 x00, Binary1280 x10, Binary1280 x01, Binary1280 x11,
            AxisSample y, AxisSample z) {
        Binary1280 z0 = y == null ? x00 : farlands$lerp(x00, x10, y.weight(), y.complement());
        Binary1280 z1 = y == null ? x01 : farlands$lerp(x01, x11, y.weight(), y.complement());
        return farlands$lerp(z0, z1, z.weight(), z.complement()).add(this.doubledOffset);
    }

    /**
     * 竖直频率为零时的四角点版本。
     *
     * <p>
     * 前提是 {@code ny} 恒为零：{@code y0} 恒为 -1、{@code y1} 恒为 0、{@code uy0} 恒为 1、{@code uy1} 恒为 0，
     * 而 {@code sCurve3(1)} 恰为 1，所以 {@code lerp(1, a, b)} 就是 {@code b}：y0 那一排角点乘以零被消掉，两次
     * 竖直插值也退化成恒等。留下的是 y 索引为 0 的四个角点，逐位与八点版本相同。
     */
    private Binary1280 coherentWithoutVertical(Binary1280 x, Binary1280 z, int seed) {
        return this.bodyWithoutVertical(prepareAxis(x), prepareAxis(z), seed);
    }

    private Binary1280 bodyWithoutVertical(AxisSample x, AxisSample z, int seed) {
        Binary1280 ix0 = farlands$lerp(
                this.doubledGradientWithoutVertical(x.u0(), z.u0(), x.lo(), z.lo(), seed),
                this.doubledGradientWithoutVertical(x.u1(), z.u0(), x.hi(), z.lo(), seed),
                x.weight(), x.complement());
        Binary1280 ix1 = farlands$lerp(
                this.doubledGradientWithoutVertical(x.u0(), z.u1(), x.lo(), z.hi(), seed),
                this.doubledGradientWithoutVertical(x.u1(), z.u1(), x.hi(), z.hi(), seed),
                x.weight(), x.complement());
        return farlands$lerp(ix0, ix1, z.weight(), z.complement()).add(this.doubledOffset);
    }

    /**
     * 单角点的梯度点积，返回真值的两倍。偏移不在这里加，由 {@link #coherent} 末尾加一次。
     *
     * <p>哈希保持 int32：{@code index} 的乘法与右移都按 int 回绕，置换表只在 256 项上取模，与
     * {@code FlowNoise.gradient} 逐字相同，是平面的系数来源。
     */
    private Binary1280 doubledGradient(Binary1280 dx, Binary1280 dy, Binary1280 dz, int ix, int iy, int iz,
            int seed) {
        int base = farlands$hashIndex(ix, iy, iz, seed);
        Binary1280 value = farlands$signedAdd(Binary1280.ZERO, this.signs[base], dx);
        value = farlands$signedAdd(value, this.signs[base + 1], dy);
        return farlands$signedAdd(value, this.signs[base + 2], dz);
    }

    /** 竖直频率为零时的点积：竖直分量恒为零，那一项整项省掉，与加上一个精确零等价。 */
    private Binary1280 doubledGradientWithoutVertical(Binary1280 dx, Binary1280 dz, int ix, int iz, int seed) {
        int base = farlands$hashIndex(ix, 0, iz, seed);
        Binary1280 value = farlands$signedAdd(Binary1280.ZERO, this.signs[base], dx);
        return farlands$signedAdd(value, this.signs[base + 2], dz);
    }

    /** 梯度表下标，与 {@code FlowNoise.gradient} 的哈希同式，int32 回绕原样保留。 */
    private static int farlands$hashIndex(int ix, int iy, int iz, int seed) {
        int index = FlowNoise.X_NOISE_GEN * ix + FlowNoise.Y_NOISE_GEN * iy + FlowNoise.Z_NOISE_GEN * iz
                + FlowNoise.SEED_NOISE_GEN * seed;
        index ^= index >> FlowNoise.SHIFT_NOISE_GEN;
        index &= 0xFF;
        return index * 4;
    }

    /** 按符号加减，零跳过。梯度分量只有这三个取值。 */
    private static Binary1280 farlands$signedAdd(Binary1280 value, int sign, Binary1280 term) {
        if (sign > 0) {
            return value.add(term);
        }
        if (sign < 0) {
            return value.subtract(term);
        }
        return value;
    }

    /** {@code u * u * (3 - 2u)}，照 {@code FlowNoise.sCurve3} 的写法，不写展开式。 */
    private static Binary1280 farlands$sCurve3(Binary1280 u) {
        return u.multiply(u).multiply(THREE.subtract(TWO.multiply(u)));
    }

    /**
     * {@code (1 - t) * a + t * b}，与 {@code FlowNoise.lerp} 同式。{@code oneMinusT} 由调用方算一次共用。
     *
     * <p>保持原式的两项分开乘再加，不用 fma 合成：{@code fma} 在 Long2 里的单价约是 {@code multiply} 的 1.8 倍，
     * 一次乘加拆成两次反而更便宜，见 profile 读数。
     */
    private static Binary1280 farlands$lerp(Binary1280 a, Binary1280 b, Binary1280 t, Binary1280 oneMinusT) {
        return oneMinusT.multiply(a).add(t.multiply(b));
    }

    /**
     * 格点索引，对应 {@code FlowNoise.coherent} 的 {@code x > 0 ? (int) x : (int) x - 1}。
     *
     * <p>
     * 先向零截断、再钳到 int32，最后按符号减一：{@code (int)} 的语义就是「截断后饱和」，两步钳制的复合等价于直接
     * 钳到较窄的 int32。减一在 int 上做，{@code MIN - 1} 回绕成 {@code MAX}，与 double 版一致。
     */
    private static int farlands$lattice(Binary1280 scaled) {
        int truncated = farlands$int32(Int1024.of(scaled));
        return scaled.compareTo(Binary1280.ZERO) > 0 ? truncated : truncated - 1;
    }

    /** 把 1024 位值钳进 int32。 */
    private static int farlands$int32(Int1024 value) {
        if (value.compareTo(INT32_MAX) > 0) {
            return Integer.MAX_VALUE;
        }
        if (value.compareTo(INT32_MIN) < 0) {
            return Integer.MIN_VALUE;
        }
        return value.toInt();
    }

    /** 把梯度表换成符号表。只接受正负二分之一与零三个取值，其它值直接拒绝。 */
    private static int[] farlands$signs(Binary1280[] gradients) {
        int[] out = new int[gradients.length];
        for (int i = 0; i < gradients.length; i++) {
            Binary1280 value = gradients[i];
            if (value.compareTo(Binary1280.ZERO) == 0) {
                out[i] = 0;
            } else if (value.compareTo(HALF) == 0) {
                out[i] = 1;
            } else if (value.compareTo(HALF.negate()) == 0) {
                out[i] = -1;
            } else {
                throw new IllegalArgumentException(
                        "gradient component must be plus or minus one half or zero, got " + value);
            }
        }
        return out;
    }
}
