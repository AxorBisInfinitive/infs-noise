package com.inf.noise.system.noise.overworld.Cwg.frozen;

import java.math.BigInteger;

import com.inf.noise.system.noise.overworld.Cwg.exprecision.ExPrecisionCwgNoise;
import com.inf.noise.util.math.flow.noise.ExPrecisionFlowNoise;
import love.crysh.long2.ints.Int1024;

/**
 * 四路噪声在一个块上的冻结起点。
 *
 * <p>
 * 冻结是对整块范围的判定：某阶某轴在块内每个角点上都满足 {@code F ≥ 2^31} 或都满足 {@code F ≤ -2^31}，该轴的格点索引
 * 就与该阶无关，此后恒为 {@code MAX} 与 {@code MIN}。三轴全冻的阶才能进多项式后缀。
 *
 * <p>
 * 只用整数与指数：把频率拆成 {@code m·2^e}，判 {@code |x·m| ≥ 2^(31-e-k)}，用 {@code bitLength} 比较，不把缩放后的
 * 值转回任何窄类型，也不靠 double 的 {@code log2} 近似。
 */
public final class FreezePlan {

    /** 冻结门槛的指数：{@code |F| ≥ 2^31}。 */
    private static final int FREEZE_EXPONENT = 31;

    private final int[] starts;

    private FreezePlan(int[] starts) {
        this.starts = starts;
    }

    /** 该路的后缀起点。等于阶数表示整路没有冻结后缀。 */
    public int start(int route) {
        return this.starts[route];
    }

    public int routes() {
        return this.starts.length;
    }

    public static FreezePlan of(ExPrecisionCwgNoise[] routes, Int1024 originX, Int1024 originY, Int1024 originZ,
            int size) {
        int[] starts = new int[routes.length];
        for (int route = 0; route < routes.length; route++) {
            starts[route] = startOf(routes[route], originX, originY, originZ, size);
        }
        return new FreezePlan(starts);
    }

    private static int startOf(ExPrecisionCwgNoise route, Int1024 originX, Int1024 originY, Int1024 originZ,
            int size) {
        ExPrecisionFlowNoise.Parameters parameters = route.flow().parameters();
        int octaves = parameters.octaves();
        boolean withoutVertical = parameters.frequencyY().isZero();
        double frequencyX = parameters.frequencyX().toDouble();
        double frequencyY = withoutVertical ? 0.0 : parameters.frequencyY().toDouble();
        double frequencyZ = parameters.frequencyZ().toDouble();
        int start = octaves;
        for (int octave = octaves - 1; octave >= 0; octave--) {
            if (!frozen(originX, size, frequencyX, octave)
                    || (!withoutVertical && !frozen(originY, size, frequencyY, octave))
                    || !frozen(originZ, size, frequencyZ, octave)) {
                break;
            }
            start = octave;
        }
        return start;
    }

    /** 该轴在 {@code [origin, origin + size]} 上是否整段冻结，正侧与负侧任一成立即可。 */
    private static boolean frozen(Int1024 origin, int size, double frequency, int octave) {
        long bits = Double.doubleToRawLongBits(frequency);
        int biased = (int) ((bits >>> 52) & 0x7FFL);
        long mantissa = bits & 0xFFFFFFFFFFFFFL;
        int exponent;
        if (biased == 0) {
            exponent = -1074;
        } else {
            mantissa |= 1L << 52;
            exponent = biased - 1075;
        }
        if (mantissa == 0L) {
            // 零频率的坐标恒为 0，格点是 -1 而不是 MAX，多项式的前提不成立，不能按冻结处理。
            return false;
        }
        boolean negative = bits < 0L;
        int threshold = FREEZE_EXPONENT - (exponent + octave);
        Int1024 high = origin.add(Int1024.of((long) size));
        boolean positive = true;
        boolean atMostNegative = true;
        Int1024[] ends = { origin, high };
        for (Int1024 end : ends) {
            BigInteger product = new BigInteger(end.toBytes()).multiply(BigInteger.valueOf(mantissa));
            if (product.signum() == 0) {
                positive = false;
                atMostNegative = false;
                continue;
            }
            boolean magnitude = threshold <= 0 || product.abs().bitLength() > threshold;
            // F 的符号是 x 与 f 的符号之积：同号为正。
            boolean positiveEnd = negative == end.signum() < 0;
            if (!(positiveEnd && magnitude)) {
                positive = false;
            }
            if (!(!positiveEnd && magnitude)) {
                atMostNegative = false;
            }
        }
        return positive || atMostNegative;
    }
}
