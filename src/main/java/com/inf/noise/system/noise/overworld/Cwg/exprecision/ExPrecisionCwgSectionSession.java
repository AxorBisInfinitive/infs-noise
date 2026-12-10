package com.inf.noise.system.noise.overworld.Cwg.exprecision;

import com.inf.farlands.simulation.int1024.noise.ExPrecisionSectionSession;
import com.inf.noise.util.math.dyadic.Interval53;
import love.crysh.long2.binaries.binary1280.Binary1280;
import love.crysh.long2.ints.Int1024;

/** 掩码、渐进认证与精确补齐共用的段内坐标和求值状态。 */
final class ExPrecisionCwgSectionSession implements ExPrecisionSectionSession {

    static final int DEPTH = 3;
    private static final int SECTION_SIZE = 16;

    private final ExPrecisionCwgSimulationDensity density;
    private final ExPrecisionCwgNoise[] routes;
    private final ExPrecisionFlowProfile.Axes[] axes;
    private final Int1024[] xs;
    private final Int1024[] ys;
    private final Int1024[] zs;
    private final int cornersX;
    private final int cornersY;
    private final ExPrecisionCwgCorner[] corners;
    private final ExPrecisionFlowProgressive[][] tracks = new ExPrecisionFlowProgressive[4][];
    private final ExPrecisionFlowProfile[][] profiles = new ExPrecisionFlowProfile[4][];
    private final Binary1280[] remaining;
    private final Binary1280[] depth;
    private final Binary1280[] exact;
    private final ExPrecisionCwgSimulationDensity.YTerms[] yTerms;
    private Interval53.Interval[] volatilityIntervals;
    private Interval53.Interval[] signedYIntervals;

    ExPrecisionCwgSectionSession(ExPrecisionCwgSimulationDensity density, Int1024 originX, Int1024 originY,
            Int1024 originZ, int cellWidth, int cellHeight) {
        this.density = density;
        this.routes = new ExPrecisionCwgNoise[] {
                density.selectorNoise(), density.lowNoise(), density.highNoise(), density.depthNoise() };
        this.axes = ExPrecisionFlowProfile.Axes.forDensity(density);
        this.cornersX = SECTION_SIZE / cellWidth + 1;
        this.cornersY = SECTION_SIZE / cellHeight + 1;
        this.xs = coordinates(originX, cellWidth, this.cornersX);
        this.ys = coordinates(originY, cellHeight, this.cornersY);
        this.zs = coordinates(originZ, cellWidth, this.cornersX);
        int count = this.cornersX * this.cornersY * this.cornersX;
        this.corners = new ExPrecisionCwgCorner[count];
        this.remaining = new Binary1280[count];
        this.exact = new Binary1280[count];
        this.depth = new Binary1280[this.cornersX * this.cornersX];
        this.yTerms = new ExPrecisionCwgSimulationDensity.YTerms[this.cornersY];
    }

    private static Int1024[] coordinates(Int1024 origin, int width, int count) {
        Int1024[] result = new Int1024[count];
        result[0] = origin;
        for (int i = 1; i < count; i++) {
            result[i] = origin.add(Int1024.of((long) i * width));
        }
        return result;
    }

    Int1024 x(int i) {
        return this.xs[i];
    }

    Int1024 y(int j) {
        return this.ys[j];
    }

    Int1024 z(int k) {
        return this.zs[k];
    }

    int slot(int i, int j, int k) {
        return (i * this.cornersY + j) * this.cornersX + k;
    }

    private int ySlot(int slot) {
        return slot / this.cornersX % this.cornersY;
    }

    private int depthSlot(int slot) {
        return (slot / (this.cornersX * this.cornersY)) * this.cornersX + slot % this.cornersX;
    }

    private int routeSize(int route) {
        return route == DEPTH ? this.depth.length : this.remaining.length;
    }

    ExPrecisionCwgSimulationDensity.YTerms yTerms(int j) {
        ExPrecisionCwgSimulationDensity.YTerms result = this.yTerms[j];
        if (result == null) {
            result = this.density.yTerms(this.ys[j]);
            this.yTerms[j] = result;
        }
        return result;
    }

    Interval53.Interval combineInterval(Interval53.Interval remaining, Interval53.Interval separable,
            Interval53.Interval height, int j) {
        if (this.volatilityIntervals == null) {
            this.volatilityIntervals = new Interval53.Interval[this.cornersY];
            this.signedYIntervals = new Interval53.Interval[this.cornersY];
        }
        if (this.volatilityIntervals[j] == null) {
            ExPrecisionCwgSimulationDensity.YTerms terms = this.yTerms(j);
            this.volatilityIntervals[j] = Interval53.spanOf(terms.volatility());
            this.signedYIntervals[j] = Interval53.spanOf(terms.signedY());
        }
        return this.density.combineInterval(remaining, separable, this.volatilityIntervals[j], height,
                this.signedYIntervals[j]);
    }

    private ExPrecisionFlowProfile profile(int route, int slot) {
        int owner = route == 2 && this.axes[1] == this.axes[2] ? 1 : route;
        ExPrecisionFlowProfile[] list = this.profiles[owner];
        if (list == null) {
            list = new ExPrecisionFlowProfile[this.routeSize(route)];
            this.profiles[owner] = list;
        }
        ExPrecisionFlowProfile profile = list[slot];
        if (profile == null) {
            int k = slot % this.cornersX;
            int i = route == DEPTH ? slot / this.cornersX : slot / (this.cornersY * this.cornersX);
            Int1024 y = route == DEPTH ? Int1024.ZERO : this.ys[this.ySlot(slot)];
            profile = this.axes[owner].profile(this.xs[i], y, this.zs[k], Integer.MAX_VALUE);
            list[slot] = profile;
        }
        return profile;
    }

    private ExPrecisionFlowProgressive track(int route, int slot) {
        ExPrecisionFlowProgressive[] list = this.tracks[route];
        if (list == null) {
            list = new ExPrecisionFlowProgressive[this.routeSize(route)];
            this.tracks[route] = list;
        }
        ExPrecisionFlowProgressive track = list[slot];
        if (track == null) {
            track = new ExPrecisionFlowProgressive(this.routes[route], this.profile(route, slot));
            list[slot] = track;
        }
        return track;
    }

    Binary1280 exactPrefix(int route, int slot, int stop) {
        return stop == 0 ? Binary1280.ZERO : this.track(route, slot).exactPrefix(stop);
    }

    Interval53.Interval initialBounds(int route, int slot) {
        ExPrecisionFlowProfile.SessionBounds bounds = this.profile(route, slot).sessionBounds();
        return Interval53.between(bounds.low(), bounds.high());
    }

    private ExPrecisionCwgCorner corner(int slot) {
        ExPrecisionCwgCorner state = this.corners[slot];
        if (state == null) {
            state = new ExPrecisionCwgCorner(this.density, this.yTerms(this.ySlot(slot)), this.track(0, slot),
                    this.track(1, slot), this.track(2, slot), this.track(DEPTH, this.depthSlot(slot)),
                    this.axes[1] == this.axes[2]);
            this.corners[slot] = state;
        }
        return state;
    }

    @Override
    public boolean bounds(int corner, Binary1280[] out) {
        if (this.exact[corner] != null) {
            out[0] = this.exact[corner];
            out[1] = this.exact[corner];
            return out[0].isFinite();
        }
        return this.corner(corner).bounds(out);
    }

    @Override
    public boolean advance(int corner) {
        return this.exact[corner] == null && this.corner(corner).advance();
    }

    @Override
    public Binary1280 exact(int corner) {
        if (this.exact[corner] == null) {
            this.exact[corner] = this.corner(corner).exact();
        }
        return this.exact[corner];
    }

    @Override
    public boolean batchesExactCorners() {
        return true;
    }

    @Override
    public void exactCorners(boolean[] wanted, Binary1280[] out) {
        boolean[] missing = new boolean[out.length];
        boolean[] needDepth = new boolean[this.depth.length];
        boolean anyDepth = false;
        for (int slot = 0; slot < out.length; slot++) {
            if ((wanted != null && !wanted[slot]) || out[slot] != null) {
                continue;
            }
            if (this.exact[slot] != null) {
                out[slot] = this.exact[slot];
                continue;
            }
            missing[slot] = true;
            int horizontal = this.depthSlot(slot);
            if (this.depth[horizontal] == null) {
                needDepth[horizontal] = true;
                anyDepth = true;
            }
        }
        this.completeRemaining(missing);
        if (anyDepth) {
            ExPrecisionFlowBatch.Route batch = this.batch(DEPTH, needDepth);
            ExPrecisionFlowBatch.evaluate(batch, null, this.cornersX, 1);
            for (int horizontal = 0; horizontal < needDepth.length; horizontal++) {
                if (needDepth[horizontal]) {
                    this.depth[horizontal] = this.density.separableOf(batch.normalized(horizontal));
                }
            }
        }
        for (int slot = 0; slot < missing.length; slot++) {
            if (missing[slot]) {
                Binary1280 value = this.density.combine(this.remaining[slot], this.depth[this.depthSlot(slot)],
                        this.yTerms(this.ySlot(slot)));
                this.exact[slot] = value;
                out[slot] = value;
            }
        }
    }

    @Override
    public boolean exactRemaining(Binary1280[] out) {
        this.completeRemaining(null);
        System.arraycopy(this.remaining, 0, out, 0, out.length);
        return true;
    }

    private void completeRemaining(boolean[] wanted) {
        boolean[] missing = new boolean[this.remaining.length];
        boolean any = false;
        for (int slot = 0; slot < missing.length; slot++) {
            missing[slot] = (wanted == null || wanted[slot]) && this.remaining[slot] == null;
            any |= missing[slot];
        }
        if (!any) {
            return;
        }
        ExPrecisionFlowBatch.Route selector = this.batch(0, missing);
        ExPrecisionFlowBatch.evaluate(selector, null, this.cornersX, this.cornersY);
        Binary1280[] selected = new Binary1280[missing.length];
        boolean[] needLow = new boolean[missing.length];
        boolean[] needHigh = new boolean[missing.length];
        boolean anyLow = false;
        boolean anyHigh = false;
        for (int slot = 0; slot < missing.length; slot++) {
            if (missing[slot]) {
                Binary1280 value = this.density.selectorOf(selector.normalized(slot));
                selected[slot] = value;
                needLow[slot] = value.compareTo(Binary1280.ONE) < 0;
                needHigh[slot] = value.compareTo(Binary1280.ZERO) > 0;
                anyLow |= needLow[slot];
                anyHigh |= needHigh[slot];
            }
        }
        ExPrecisionFlowBatch.Route low = anyLow ? this.batch(1, needLow) : null;
        ExPrecisionFlowBatch.Route high = anyHigh ? this.batch(2, needHigh) : null;
        if (low != null && high != null && this.axes[1] == this.axes[2]) {
            ExPrecisionFlowBatch.evaluate(low, high, this.cornersX, this.cornersY);
        } else {
            if (low != null) {
                ExPrecisionFlowBatch.evaluate(low, null, this.cornersX, this.cornersY);
            }
            if (high != null) {
                ExPrecisionFlowBatch.evaluate(high, null, this.cornersX, this.cornersY);
            }
        }
        for (int slot = 0; slot < missing.length; slot++) {
            if (missing[slot]) {
                this.remaining[slot] = this.density.remainingFrom(selected[slot],
                        needLow[slot] ? low.normalized(slot) : null, needHigh[slot] ? high.normalized(slot) : null);
            }
        }
    }

    private ExPrecisionFlowBatch.Route batch(int route, boolean[] wanted) {
        ExPrecisionFlowProfile[] selected = new ExPrecisionFlowProfile[wanted.length];
        for (int slot = 0; slot < wanted.length; slot++) {
            if (wanted[slot]) {
                selected[slot] = this.profile(route, slot);
            }
        }
        return new ExPrecisionFlowBatch.Route(this.routes[route], selected, this.tracks[route]);
    }
}
