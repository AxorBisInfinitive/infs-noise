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

    private final ExPrecisionCwgSimulationDensity density;
    private final Int1024 originX;
    private final Int1024 originY;
    private final Int1024 originZ;
    private final int cellWidth;
    private final int cellHeight;
    private final int cornersX;
    private final int cornersY;
    private final ExPrecisionCwgCorner[] corners;
    private ExPrecisionFlowProgressive[] depths;
    private ExPrecisionFlowProfile.Axes[] axes;

    ExPrecisionCwgSectionSession(ExPrecisionCwgSimulationDensity density, Int1024 originX, Int1024 originY,
            Int1024 originZ, int cellWidth, int cellHeight) {
        this.density = density;
        this.originX = originX;
        this.originY = originY;
        this.originZ = originZ;
        this.cellWidth = cellWidth;
        this.cellHeight = cellHeight;
        this.cornersX = SECTION_SIZE / cellWidth + 1;
        this.cornersY = SECTION_SIZE / cellHeight + 1;
        this.corners = new ExPrecisionCwgCorner[this.cornersX * this.cornersY * this.cornersX];
    }

    private ExPrecisionCwgCorner corner(int slot) {
        ExPrecisionCwgCorner state = this.corners[slot];
        if (state != null) {
            return state;
        }
        if (this.axes == null) {
            this.depths = new ExPrecisionFlowProgressive[this.cornersX * this.cornersX];
            this.axes = ExPrecisionFlowProfile.Axes.forDensity(this.density);
        }
        int k = slot % this.cornersX;
        int j = slot / this.cornersX % this.cornersY;
        int i = slot / (this.cornersX * this.cornersY);
        Int1024 x = this.originX.add(Int1024.of((long) i * this.cellWidth));
        Int1024 y = this.originY.add(Int1024.of((long) j * this.cellHeight));
        Int1024 z = this.originZ.add(Int1024.of((long) k * this.cellWidth));
        int depthSlot = i * this.cornersX + k;
        ExPrecisionFlowProgressive depth = this.depths[depthSlot];
        if (depth == null) {
            depth = new ExPrecisionFlowProgressive(this.density.depthNoise(),
                    this.axes[3].profile(x, Int1024.ZERO, z, Integer.MAX_VALUE));
            this.depths[depthSlot] = depth;
        }
        state = new ExPrecisionCwgCorner(this.density, x, y, z, depth, this.axes);
        this.corners[slot] = state;
        return state;
    }

    @Override
    public boolean bounds(int corner, Binary1280[] out) {
        return this.corner(corner).bounds(out);
    }

    @Override
    public boolean advance(int corner) {
        return this.corner(corner).advance();
    }

    @Override
    public Binary1280 exact(int corner) {
        return this.corner(corner).exact();
    }
}
