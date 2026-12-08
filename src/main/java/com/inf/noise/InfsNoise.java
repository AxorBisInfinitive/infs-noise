package com.inf.noise;

import com.inf.farlands.simulation.registry.SimulationRegistries;
import com.inf.farlands.terrain.registry.FarlandsSystems;
import com.inf.farlands.terrain.registry.SystemId;
import com.inf.noise.system.block.misc.Sierpinski.SierpinskiPyramidSimulationBlockSystem;
import com.inf.noise.system.noise.overworld.Cwg.CwgNoiseSystem;
import com.inf.noise.system.noise.overworld.Cwg.exprecision.ExPrecisionCwgSimulationNoiseSystem;
import com.inf.noise.system.noise.overworld.Cwg.simulation.CwgSimulationNoiseSystem;
import com.inf.noise.system.noise.overworld.Sine.SineSimulationNoiseSystem;

import net.fabricmc.api.ModInitializer;
import net.minecraft.resources.Identifier;

public final class InfsNoise implements ModInitializer {
    public static final String MOD_ID = "infs-noise";

    @Override
    public void onInitialize() {
        FarlandsSystems.registerTerrain(
                new SystemId(
                        id("overworld_cwg_noise_system")),
                CwgNoiseSystem.class);
        SimulationRegistries.register(
                new SystemId(
                        id("simulation_cwg_noise_system")),
                CwgSimulationNoiseSystem.class);
        // 与上一条同地形，但坐标、权重与密度全走 Int1024 与 Binary1280，用于核对超出 double 的距离。
        SimulationRegistries.register(
                new SystemId(
                        id("simulation_ex_precision_cwg_noise_system")),
                ExPrecisionCwgSimulationNoiseSystem.class);
        // 测试用：双向正弦波纹地形，用来肉眼核对方向、镜像与 2^63 之外的表现。
        SimulationRegistries.register(
                new SystemId(
                        id("simulation_sine_noise_system")),
                SineSimulationNoiseSystem.class);
        SimulationRegistries.register(
                new SystemId(
                        id("simulation_sierpinski_pyramid_block_system")),
                SierpinskiPyramidSimulationBlockSystem.class);
    }

    public static Identifier id(String value) {
        return Identifier.fromNamespaceAndPath(MOD_ID, value);
    }
}
