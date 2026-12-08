package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import java.util.Set;
import java.util.concurrent.ThreadLocalRandom;

import com.inf.farlands.simulation.int1024.SimulationNoiseSystem;
import com.inf.farlands.simulation.int1024.noise.Aquifer;
import com.inf.farlands.simulation.int1024.noise.FluidPicker;
import com.inf.farlands.simulation.int1024.noise.FluidStatus;
import com.inf.farlands.simulation.int1024.noise.Random;
import com.inf.farlands.simulation.int1024.noise.Router;
import com.inf.farlands.simulation.int1024.noise.Settings;
import com.inf.farlands.terrain.registry.SystemArgs;
import com.inf.farlands.terrain.registry.SystemDefaultParams;
import com.inf.farlands.terrain.registry.SystemParamSpec;
import com.inf.farlands.terrain.registry.SystemParams;
import com.inf.farlands.terrain.registry.SystemsData.Arg;
import com.inf.noise.system.noise.overworld.Cwg.CwgDensity;
import love.crysh.long2.ints.Int1024;

import net.minecraft.network.chat.Component;
import net.minecraft.world.level.block.Blocks;
import net.minecraft.world.level.block.state.BlockState;

/**
 * 精确版的模拟 Cwg 系统：四路八度噪声加一条密度链，全部在 Int1024 与 Binary1280 上算。
 *
 * <p>
 * 参数面与 {@code CwgSimulationNoiseSystem} 逐条相同：同样的键名、同样的字面默认值、同样的三类单参数判据与一条
 * 跨字段规则。改一处就要两边一起改，否则同一份档案在两个系统里都读不出来。
 *
 * <p>
 * 与 double 版的关系是「同机制、不同位宽」：格点饱和、{@code x1} 回绕、梯度表、哈希与八度顺序逐字照抄，所以穹顶
 * 仍是同一张平面；坐标、权重、角点与八度和的位宽从 53 位提到 1252 位，所以在 double 算不动的距离上仍然有定义。
 *
 * <p>
 * 选它之后，填充器按 {@code ExPrecisionDensity} 认出精确链，走 {@code ExPrecisionCellSampler}。密度类同时实现
 * {@code ExPrecisionInterpolatedDensity}，所以按 cell 采样插值，与 double 版的分支选择一致。
 */
public final class ExPrecisionCwgSimulationNoiseSystem implements SimulationNoiseSystem {

    /** 水平方向每 4 格一个 cell，竖直方向每 8 格一个，故频率除 4 与 8。 */
    private static final double SELECTOR_FREQUENCY_XZ = (684.412 / 80.0 / 128.0) / 4.0;
    private static final double SELECTOR_FREQUENCY_Y = (684.412 / 80.0 / 128.0) / 8.0;
    private static final double LOW_HIGH_FREQUENCY_XZ = (684.412 / 32768.0) / 4.0;
    private static final double LOW_HIGH_FREQUENCY_Y = (684.412 / 32768.0) / 8.0;
    private static final double DEPTH_FREQUENCY_XZ = (200.0 / 32768.0) / 4.0;

    /** 形状样条的替代输入，与 double 版同值：0 与 1 分别给出 height 64 与 volatility 64。 */
    private static final double HEIGHT_SOURCE = 0.0;

    private static final double FACTOR_SOURCE = 1.0;

    /**
     * 声明：与 {@code CwgSimulationNoiseSystem} 逐项相同。键名在声明与读取两处各出现一次，两处不一致会在构造时以
     * 缺参数抛出，不会静默取默认值。
     */
    @SystemDefaultParams
    public static final SystemParams DEFAULT_PARAMS = SystemParams.of(
            SystemParamSpec.ofBoolean("farLands").define(true).build(),
            SystemParamSpec.ofLong("seed")
                    .keyword("", () -> Arg.ofLong(ThreadLocalRandom.current().nextLong()),
                            "createWorld.tab.infs-farlands.param.seed.random")
                    .build(),
            sampleSize("noiseSampleSizeX", 4),
            sampleSize("noiseSampleSizeY", 8),
            sampleSize("noiseSampleSizeZ", 4),

            SystemParamSpec.ofDouble("selectorNoiseFactor").define(12.75).build(),
            SystemParamSpec.ofDouble("selectorNoiseOffset").define(0.5).build(),
            frequency("selectorNoiseFrequencyX", SELECTOR_FREQUENCY_XZ),
            frequency("selectorNoiseFrequencyY", SELECTOR_FREQUENCY_Y),
            frequency("selectorNoiseFrequencyZ", SELECTOR_FREQUENCY_XZ),
            octaves("selectorNoiseOctaves", 8),

            SystemParamSpec.ofDouble("lowNoiseFactor").define(1.0).build(),
            SystemParamSpec.ofDouble("lowNoiseOffset").define(0.0).build(),
            frequency("lowNoiseFrequencyX", LOW_HIGH_FREQUENCY_XZ),
            frequency("lowNoiseFrequencyY", LOW_HIGH_FREQUENCY_Y),
            frequency("lowNoiseFrequencyZ", LOW_HIGH_FREQUENCY_XZ),
            octaves("lowNoiseOctaves", 16),

            SystemParamSpec.ofDouble("highNoiseFactor").define(1.0).build(),
            SystemParamSpec.ofDouble("highNoiseOffset").define(0.0).build(),
            frequency("highNoiseFrequencyX", LOW_HIGH_FREQUENCY_XZ),
            frequency("highNoiseFrequencyY", LOW_HIGH_FREQUENCY_Y),
            frequency("highNoiseFrequencyZ", LOW_HIGH_FREQUENCY_XZ),
            octaves("highNoiseOctaves", 16),

            SystemParamSpec.ofDouble("depthNoiseFactor").define(1.024).build(),
            SystemParamSpec.ofDouble("depthNoiseOffset").define(0.0).build(),
            frequency("depthNoiseFrequencyX", DEPTH_FREQUENCY_XZ),
            frequency("depthNoiseFrequencyZ", DEPTH_FREQUENCY_XZ),
            octaves("depthNoiseOctaves", 16),

            SystemParamSpec.ofDouble("heightFactor").define(64.0).build(),
            SystemParamSpec.ofDouble("heightOffset").define(64.0).build(),
            SystemParamSpec.ofDouble("heightVariationFactor").define(64.0).build(),
            SystemParamSpec.ofDouble("heightVariationOffset").define(0.0).build(),
            SystemParamSpec.ofDouble("specialHeightVariationFactorBelowAverageY").define(0.25).build())
            .withConstraint(SystemParams.rule(Set.of("noiseSampleSizeX", "noiseSampleSizeZ"), args -> {
                int x = args.getInt("noiseSampleSizeX");
                int z = args.getInt("noiseSampleSizeZ");
                return x == z ? null
                        : Component.translatable("createWorld.tab.infs-farlands.param.error.sample_xz_equal", x, z);
            }));

    /** 采样格边长，只允许 4、8、16，其它取值会让 cell 边长不整除 16。 */
    private static SystemParamSpec sampleSize(String key, int value) {
        return SystemParamSpec.ofInt(key).define(value)
                .check(v -> v == 4 || v == 8 || v == 16,
                        v -> Component.translatable("createWorld.tab.infs-farlands.param.error.sample_size", key, v))
                .build();
    }

    /** 频率必须为正的有限值。0 会让该路恒定，NaN 会让比较全部为假。 */
    private static SystemParamSpec frequency(String key, double value) {
        return SystemParamSpec.ofDouble(key).define(value)
                .check(v -> v > 0.0 && !Double.isInfinite(v),
                        v -> Component.translatable("createWorld.tab.infs-farlands.param.error.frequency", key, v))
                .build();
    }

    /** 八度数，超出这个区间时叠加结果不可用。 */
    private static SystemParamSpec octaves(String key, int value) {
        return SystemParamSpec.ofInt(key).define(value)
                .check(v -> v >= 1 && v <= 30,
                        v -> Component.translatable("createWorld.tab.infs-farlands.param.error.octaves", key, v))
                .build();
    }

    private final ExPrecisionCwgNoise selector;
    private final ExPrecisionCwgNoise low;
    private final ExPrecisionCwgNoise high;
    private final ExPrecisionCwgNoise depth;
    private final CwgDensity.Ops ops;
    private final int noiseSampleSizeX;
    private final int noiseSampleSizeY;

    /** 原始路由和派生路由作为一个快照发布，避免并发时错配。 */
    private record RouterCache(Router vanilla, Router adapted) {
    }

    private volatile RouterCache routerCache;

    public ExPrecisionCwgSimulationNoiseSystem(SystemArgs args) {
        // 开关与折叠是反的：farLands 打开才不折叠，穹顶才形成。
        boolean foldCoordinates = !args.getBoolean("farLands");
        this.noiseSampleSizeX = args.getInt("noiseSampleSizeX");
        this.noiseSampleSizeY = args.getInt("noiseSampleSizeY");
        // 四个种子按顺序取自同一条随机流，顺序换了四路噪声互换。
        java.util.Random random = new java.util.Random(args.getLong("seed"));
        this.selector = new ExPrecisionCwgNoise(args.getDouble("selectorNoiseFrequencyX"),
                args.getDouble("selectorNoiseFrequencyY"), args.getDouble("selectorNoiseFrequencyZ"),
                args.getInt("selectorNoiseOctaves"), ExPrecisionCwgNoise.foldSeed(random.nextLong()), foldCoordinates);
        this.low = new ExPrecisionCwgNoise(args.getDouble("lowNoiseFrequencyX"),
                args.getDouble("lowNoiseFrequencyY"), args.getDouble("lowNoiseFrequencyZ"),
                args.getInt("lowNoiseOctaves"), ExPrecisionCwgNoise.foldSeed(random.nextLong()), foldCoordinates);
        this.high = new ExPrecisionCwgNoise(args.getDouble("highNoiseFrequencyX"),
                args.getDouble("highNoiseFrequencyY"), args.getDouble("highNoiseFrequencyZ"),
                args.getInt("highNoiseOctaves"), ExPrecisionCwgNoise.foldSeed(random.nextLong()), foldCoordinates);
        // depth 只有水平两轴，竖直频率为 0，因此不参与竖直方向的饱和。
        this.depth = new ExPrecisionCwgNoise(args.getDouble("depthNoiseFrequencyX"), 0.0,
                args.getDouble("depthNoiseFrequencyZ"), args.getInt("depthNoiseOctaves"),
                ExPrecisionCwgNoise.foldSeed(random.nextLong()), foldCoordinates);

        this.ops = new CwgDensity.Ops(args.getDouble("selectorNoiseFactor"),
                args.getDouble("selectorNoiseOffset"), args.getDouble("lowNoiseFactor"),
                args.getDouble("lowNoiseOffset"), args.getDouble("highNoiseFactor"),
                args.getDouble("highNoiseOffset"), args.getDouble("depthNoiseFactor"),
                args.getDouble("depthNoiseOffset"), args.getDouble("heightFactor"),
                args.getDouble("heightOffset"), args.getDouble("heightVariationFactor"),
                args.getDouble("heightVariationOffset"),
                args.getDouble("specialHeightVariationFactorBelowAverageY"));
    }

    /**
     * 协变返回类型是本系统被填充器认出的入口：填充器按 {@code ExPrecisionDensity} 分派，不看路由的静态类型。
     */
    @Override
    public ExPrecisionCwgSimulationDensity createFinalDensity(Router router) {
        return new ExPrecisionCwgSimulationDensity(this.selector, this.low, this.high, this.depth,
                HEIGHT_SOURCE, FACTOR_SOURCE, this.ops);
    }

    /**
     * 整条路由只换 finalDensity，其余字段照抄。填充器每段调一次，所以按路由身份缓存。
     *
     * <p>按输入路由对象的身份缓存，键和值在同一个不可变对象中发布。
     */
    @Override
    public Router createRouter(Router vanilla) {
        RouterCache cache = this.routerCache;
        if (cache != null && cache.vanilla() == vanilla) {
            return cache.adapted();
        }
        Router adapted = vanilla.withFinalDensity(this.createFinalDensity(vanilla));
        this.routerCache = new RouterCache(vanilla, adapted);
        return adapted;
    }

    /** cell 网格按采样格换算：cell 边长是采样格乘 4，水平只有一个分量。 */
    @Override
    public int noiseSizeXZ() {
        return this.noiseSampleSizeX / 4;
    }

    @Override
    public int noiseSizeY() {
        return this.noiseSampleSizeY / 4;
    }

    /** 液面取 MIN_VALUE 恒出空气。否则密度非正的留空半边会被默认 picker 填成水或岩浆。 */
    @Override
    public FluidPicker createFluidPicker(Settings settings) {
        return (x, y, z) -> new FluidStatus(Int1024.MIN_VALUE, Blocks.AIR.defaultBlockState());
    }

    /**
     * 密度为正交给默认方块，非正接管成空气。与 picker 同义，省掉含水层的网格取样。
     *
     * <p>
     * 精确值到这里已被 {@code toDouble()} 压回 double，但正负不变：溢出给正负无穷，符号仍对。含水层只做符号判定，
     * 所以这一层不需要精确入口。
     */
    @Override
    public Aquifer createAquifer(Settings settings, Int1024 sectionX, Int1024 sectionY, Int1024 sectionZ,
            Router router, Random random, FluidPicker picker) {
        return new Aquifer() {

            @Override
            public BlockState computeSubstance(Int1024 x, Int1024 y, Int1024 z, double density) {
                return density > 0.0 ? null : Blocks.AIR.defaultBlockState();
            }

            @Override
            public boolean shouldScheduleFluidUpdate() {
                return false;
            }
        };
    }
}
