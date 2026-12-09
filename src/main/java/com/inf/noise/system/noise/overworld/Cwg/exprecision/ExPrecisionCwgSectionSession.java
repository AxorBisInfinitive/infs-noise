package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import com.inf.farlands.simulation.int1024.noise.ExPrecisionSectionSession;
import love.crysh.long2.binaries.binary1280.Binary1280;
import love.crysh.long2.ints.Int1024;

/**
 * 一个 section 的会话：75 个角点加按 XZ 共享的 depth 渐进状态。
 *
 * <p>
 * 角点索引与采样器同一套：{@code (i * cornersY + j) * cornersZ + k}，
 * {@code cornersX = cornersZ = 16 / cellWidth + 1}、{@code cornersY = 16 / cellHeight + 1}。坐标按
 * {@code origin + 格号 * 边长} 铺，包含段外那一圈，全程 Int1024，不经过 double。
 *
 * <p>
 * depth 的竖直频率恒为零，同一个 (i, k) 上的三个 j 共用一份渐进状态，所以 75 个角点只开 25 路 depth。
 *
 * <p>
 * 预算不在这里：推进的次数由采样器计，本类只回答「这一轮有没有进展」。
 */
final class ExPrecisionCwgSectionSession implements ExPrecisionSectionSession {

    private static final int SECTION_SIZE = 16;

    private final ExPrecisionCwgCorner[] corners;

    ExPrecisionCwgSectionSession(ExPrecisionCwgSimulationDensity density, Int1024 originX, Int1024 originY,
            Int1024 originZ, int cellWidth, int cellHeight) {
        int cornersX = SECTION_SIZE / cellWidth + 1;
        int cornersY = SECTION_SIZE / cellHeight + 1;
        int cornersZ = cornersX;
        ExPrecisionFlowProgressive[] depths = new ExPrecisionFlowProgressive[cornersX * cornersZ];
        this.corners = new ExPrecisionCwgCorner[cornersX * cornersY * cornersZ];
        for (int i = 0; i < cornersX; i++) {
            Int1024 x = originX.add(Int1024.of((long) i * cellWidth));
            for (int j = 0; j < cornersY; j++) {
                Int1024 y = originY.add(Int1024.of((long) j * cellHeight));
                for (int k = 0; k < cornersZ; k++) {
                    Int1024 z = originZ.add(Int1024.of((long) k * cellWidth));
                    int depthSlot = i * cornersZ + k;
                    ExPrecisionFlowProgressive depth = depths[depthSlot];
                    if (depth == null) {
                        // depth 的竖直频率为零，y 传零只是为了成形；同一个 (i, k) 的三个 j 共用这一份。
                        depth = new ExPrecisionFlowProgressive(density.depthNoise(), x, Int1024.ZERO, z);
                        depths[depthSlot] = depth;
                    }
                    this.corners[(i * cornersY + j) * cornersZ + k] =
                            new ExPrecisionCwgCorner(density, x, y, z, depth);
                }
            }
        }
    }

    @Override
    public boolean bounds(int corner, Binary1280[] out) {
        ExPrecisionCwgCorner state = this.corners[corner];
        return state != null && state.bounds(out);
    }

    @Override
    public boolean advance(int corner) {
        ExPrecisionCwgCorner state = this.corners[corner];
        return state != null && state.advance();
    }

    @Override
    public Binary1280 exact(int corner) {
        return this.corners[corner].exact();
    }
}
