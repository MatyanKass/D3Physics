package com.matyankass.d3physics;

import android.app.AlertDialog;
import android.app.GameManager;
import android.app.GameState;
import android.app.NativeActivity;
import android.graphics.Rect;
import android.os.Build;
import android.os.Bundle;
import android.os.PowerManager;
import android.view.Display;
import android.view.DisplayCutout;
import android.view.View;
import android.view.WindowInsets;
import android.view.WindowManager;
import java.util.Arrays;

/** What native code cannot ask by itself: full screen, cut-outs, the fastest display mode, heat. */
public class DemoActivity extends NativeActivity {
    private volatile int[] insets = {0, 0, 0, 0};

    @Override
    protected void onCreate(Bundle state) {
        super.onCreate(state);
        WindowManager.LayoutParams lp = getWindow().getAttributes();
        if (Build.VERSION.SDK_INT >= 28) lp.layoutInDisplayCutoutMode = WindowManager.LayoutParams.LAYOUT_IN_DISPLAY_CUTOUT_MODE_SHORT_EDGES;
        if (Build.VERSION.SDK_INT >= 23) lp.preferredDisplayModeId = fastest().getModeId();
        getWindow().setAttributes(lp);
        View root = getWindow().getDecorView();
        root.setOnApplyWindowInsetsListener((v, in) -> { readInsets(in); return v.onApplyWindowInsets(in); });
        if (Build.VERSION.SDK_INT >= 29) root.addOnLayoutChangeListener((v, l, t, r, b, ol, ot, or, ob) -> {
            int side = Math.round(48 * getResources().getDisplayMetrics().density);   // steering starts near the edge
            v.setSystemGestureExclusionRects(Arrays.asList(new Rect(0, b / 2, side, b), new Rect(r - side, b / 2, r, b)));
        });
        hideBars();
    }

    @Override
    public void onWindowFocusChanged(boolean has) {
        super.onWindowFocusChanged(has);
        if (has) hideBars();
    }

    private void readInsets(WindowInsets in) {
        if (Build.VERSION.SDK_INT < 28) return;
        DisplayCutout c = in.getDisplayCutout();
        insets = c == null ? new int[] {0, 0, 0, 0}
                : new int[] {c.getSafeInsetLeft(), c.getSafeInsetTop(), c.getSafeInsetRight(), c.getSafeInsetBottom()};
    }

    @SuppressWarnings("deprecation")
    private Display.Mode fastest() {
        Display d = getWindowManager().getDefaultDisplay();
        Display.Mode now = d.getMode(), best = now;
        for (Display.Mode m : d.getSupportedModes())
            if (m.getPhysicalWidth() == now.getPhysicalWidth() && m.getPhysicalHeight() == now.getPhysicalHeight()
                    && m.getRefreshRate() > best.getRefreshRate() + 0.5f && m.getRefreshRate() < 145) best = m;
        return best;
    }

    /** From native code: left, top, right, bottom in pixels that a cut-out takes. */
    public int[] safeInsets() { return insets; }

    @SuppressWarnings("deprecation")
    public float refreshRate() { return getWindowManager().getDefaultDisplay().getRefreshRate(); }

    /** What the display could do; the rate now may be lower. */
    public float bestRate() { return Build.VERSION.SDK_INT >= 23 ? fastest().getRefreshRate() : refreshRate(); }

    /** PowerManager.THERMAL_STATUS_*; -1 where Android does not tell (before 10). */
    public int thermalStatus() {
        if (Build.VERSION.SDK_INT < 29) return -1;
        PowerManager pm = (PowerManager) getSystemService(POWER_SERVICE);
        return pm == null ? -1 : pm.getCurrentThermalStatus();
    }

    /** How near the phone is to being slowed down: 1 is there, NaN unknown (before 11). */
    public float thermalHeadroom() {
        if (Build.VERSION.SDK_INT < 30) return Float.NaN;
        PowerManager pm = (PowerManager) getSystemService(POWER_SERVICE);
        return pm == null ? Float.NaN : pm.getThermalHeadroom(0);
    }

    /** Something without which the demo cannot run: say so instead of a black screen. */
    public void showError(String text) {
        runOnUiThread(() -> { if (!isFinishing()) new AlertDialog.Builder(this).setTitle("Не запустилось").setMessage(text)
                .setPositiveButton("Закрыть", (d, w) -> finish()).setCancelable(false).show(); });
    }

    /** What the owner told the phone about power, as far as Android shows it: a low clock can come from there. */
    public String powerMode() {
        PowerManager pm = (PowerManager) getSystemService(POWER_SERVICE);
        String s = pm != null && pm.isPowerSaveMode() ? "экономия включена" : "экономия выключена";
        if (Build.VERSION.SDK_INT < 31) return s;
        GameManager g = (GameManager) getSystemService(GAME_SERVICE);
        if (g == null) return s;
        if (Build.VERSION.SDK_INT >= 33) g.setGameState(new GameState(false, GameState.MODE_GAMEPLAY_UNINTERRUPTIBLE));
        switch (g.getGameMode()) {
            case GameManager.GAME_MODE_STANDARD: return s + ", режим игр обычный";
            case GameManager.GAME_MODE_PERFORMANCE: return s + ", режим игр быстрый";
            case GameManager.GAME_MODE_BATTERY: return s + ", режим игр бережливый";
            default: return s + ", режим игр " + g.getGameMode();
        }
    }

    public String deviceName() { return Build.MANUFACTURER + " " + Build.MODEL + ", Android " + Build.VERSION.RELEASE; }

    @SuppressWarnings("deprecation")
    private void hideBars() {
        getWindow().getDecorView().setSystemUiVisibility(View.SYSTEM_UI_FLAG_IMMERSIVE_STICKY | View.SYSTEM_UI_FLAG_LAYOUT_STABLE
                | View.SYSTEM_UI_FLAG_LAYOUT_HIDE_NAVIGATION | View.SYSTEM_UI_FLAG_LAYOUT_FULLSCREEN
                | View.SYSTEM_UI_FLAG_HIDE_NAVIGATION | View.SYSTEM_UI_FLAG_FULLSCREEN);
    }
}
