import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import butter, lfilter
from pathlib import Path
import zipfile
from matplotlib.widgets import Slider


# ==================================================
# DATA SOURCE
# ==================================================

# DATA_SOURCE = Path(
#     "/Users/jpalmer/Desktop/FUSI/HobbesfusiFUSAug312026.zip"
# )

DATA_SOURCE = Path(
    "/Users/jpalmer/Downloads/hobbes_20261106.zip"
)
#/System/Volumes/Data/v/raid1b/backup/jpalmer/FUS/HobbesfusiFUSAug312026         Acq_2026_08_31_14_46_09
#/System/Volumes/Data/v/raid1b/backup/jpalmer/FUS/HobbesFusiFusSeptember16th2026/Acq_2026_09_16_10_22_12
#/System/Volumes/Data/v/raid1b/backup/jpalmer/FUS/HobbesOct9th2026/Acq_2026_10_09_12_12_53
# ==================================================
# ACQUISITION AND BF NUMBER
# ==================================================

ACQUISITION = "Acq_2026_11_06_12_04_00"
BF_NUMBER = 5


# ==================================================
# SAVE SETTINGS
# ==================================================

Save = True
DATE = "20261106"


# ==================================================
# EXPECTED BF FILENAME
# ==================================================

BF_FILENAME = f"P7-4__BF_{BF_NUMBER:03d}.bin"


# ==================================================
# OUTPUT DIRECTORY
# ==================================================

CODE_DIR = Path(__file__).resolve().parent
BASE_DIR = CODE_DIR.parent

OUTPUT_DIR = BASE_DIR / "fUSI_FUS_output" / "PDs"

if Save:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ==================================================
# FIND BF FILE
# ==================================================

def find_bf_file(data_source, acquisition, bf_filename):

    matches = []

    # --------------------------------------------------
    # ZIP FILE
    # --------------------------------------------------

    if data_source.is_file() and data_source.suffix.lower() == ".zip":

        print(f"Reading from ZIP: {data_source}")
        print(f"Searching acquisition: {acquisition}")
        print(f"Searching for BF file: {bf_filename}")

        with zipfile.ZipFile(data_source, "r") as z:

            for name in z.namelist():

                normalized = name.replace("\\", "/")
                parts = normalized.strip("/").split("/")

                if acquisition not in parts:
                    continue

                if parts[-1] == bf_filename:
                    matches.append(name)

            if not matches:
                raise FileNotFoundError(
                    f"Could not find {bf_filename} "
                    f"inside acquisition {acquisition} in {data_source}"
                )

            matches.sort()

            print(f"\nFound BF file: {matches[0]}")

            if len(matches) > 1:
                print(
                    f"Warning: found {len(matches)} matching files. "
                    "Using the first match."
                )

            raw = z.read(matches[0])

            return raw, matches[0]

    # --------------------------------------------------
    # EXTRACTED FOLDER
    # --------------------------------------------------

    elif data_source.is_dir():

        print(f"Reading from folder: {data_source}")
        print(f"Searching acquisition: {acquisition}")
        print(f"Searching for BF file: {bf_filename}")

        acquisition_dirs = [
            path for path in data_source.rglob(acquisition)
            if path.is_dir()
        ]

        if data_source.name == acquisition:
            acquisition_dirs.insert(0, data_source)

        if not acquisition_dirs:
            raise FileNotFoundError(
                f"Could not find acquisition folder {acquisition} "
                f"under {data_source}"
            )

        for acquisition_dir in acquisition_dirs:

            for path in acquisition_dir.rglob(bf_filename):

                if path.is_file():
                    matches.append(path)

        if not matches:
            raise FileNotFoundError(
                f"Could not find {bf_filename} inside acquisition "
                f"{acquisition} under {data_source}"
            )

        matches.sort(key=lambda path: str(path))

        print(f"\nFound BF file: {matches[0]}")

        if len(matches) > 1:
            print(
                f"Warning: found {len(matches)} matching files. "
                "Using the first match."
            )

        return matches[0].read_bytes(), matches[0]

    else:

        raise FileNotFoundError(
            f"DATA_SOURCE does not exist or is not a ZIP/folder:\n"
            f"{data_source}"
        )


# ==================================================
# SELECT A POINT INSIDE AN IMAGE AXES
# ==================================================

def select_point_on_axes(fig, ax, prompt):

    selected_point = []

    print(prompt)

    def on_click(event):

        if event.inaxes is not ax:
            return

        if (
            event.button == 1
            and event.xdata is not None
            and event.ydata is not None
        ):
            selected_point.append((event.xdata, event.ydata))

    callback_id = fig.canvas.mpl_connect(
        "button_press_event",
        on_click
    )

    try:

        while not selected_point and plt.fignum_exists(fig.number):
            plt.pause(0.05)

    finally:

        fig.canvas.mpl_disconnect(callback_id)

    if not selected_point:
        raise RuntimeError(
            "Figure was closed before an ROI point was selected."
        )

    return selected_point[0]


# ==================================================
# FIND AND READ BF FILE
# ==================================================

raw, found_file = find_bf_file(
    DATA_SOURCE,
    ACQUISITION,
    BF_FILENAME
)


# ==================================================
# CONVERT BINARY DATA TO COMPLEX IQ
# ==================================================

data = np.frombuffer(
    raw,
    dtype="<c16"
)


# ==================================================
# EXPECTED DIMENSIONS
# ==================================================

NZ = 339
NX = 38
NT = 200

expected = NZ * NX * NT

if data.size != expected:

    raise RuntimeError(
        f"Expected {expected} complex samples, "
        f"but found {data.size}"
    )


# ==================================================
# RESHAPE INTO Z x X x TIME
# ==================================================

cube = data.reshape(
    (NZ, NX, NT),
    order="F"
)

print("Loaded cube:", cube.shape)


# ==================================================
# BUTTERWORTH HIGH-PASS FILTER PARAMETERS
# ==================================================

fs = 250
cutoff = 30
order = 4

B, A = butter(
    order,
    cutoff / (fs / 2),
    btype="high"
)

print("Butterworth filter coefficients:")
print("B =", B)
print("A =", A)


# ==================================================
# SUBTRACT FIRST FRAME FROM ALL FRAMES
# ==================================================

cube = cube - cube[:, :, 0][:, :, np.newaxis]


# ==================================================
# APPLY BUTTERWORTH FILTER
# ==================================================

filtered = lfilter(
    B,
    A,
    cube,
    axis=2
)

print("Filtered cube:", filtered.shape)


# ==================================================
# GENERATE EIGHT INDIVIDUAL PD IMAGES
# ==================================================

WINDOW = 25
N_IMAGES = NT // WINDOW

power_doppler = np.empty(
    (N_IMAGES, NZ, NX),
    dtype=np.float32
)

for i in range(N_IMAGES):

    start = i * WINDOW
    end = (i + 1) * WINDOW

    q = filtered[:, :, start:end]

    power_doppler[i] = np.sum(
        np.abs(q) ** 2,
        axis=2
    )

print("Power Doppler shape:", power_doppler.shape)


# ==================================================
# CREATE COMPOSITE PD IMAGE FROM ALL 200 FRAMES
# ==================================================

# Sum the power from all eight 25-frame PD images.
# The resulting image represents all 200 IQ frames.

composite_power = np.sum(
    power_doppler,
    axis=0
)

print("Composite PD shape:", composite_power.shape)


# ==================================================
# CONVERT INDIVIDUAL PD IMAGES TO dB
# ==================================================

power_doppler_safe = np.maximum(
    power_doppler,
    1e-12
)

power_db = 10 * np.log10(
    power_doppler_safe / np.max(power_doppler_safe)
)


# ==================================================
# CONVERT COMPOSITE IMAGE TO dB
# ==================================================

composite_power_safe = np.maximum(
    composite_power,
    1e-12
)

composite_db = 10 * np.log10(
    composite_power_safe / np.max(composite_power_safe)
)


# ==================================================
# DISPLAY THE EIGHT INDIVIDUAL PD IMAGES
# ==================================================

fig, axes = plt.subplots(
    1,
    8,
    figsize=(14, 7)
)

fig.subplots_adjust(
    bottom=0.22,
    top=0.82,
    wspace=0.35,
    right=0.92
)

vmin = -40
vmax = 0

images = []

for i, ax in enumerate(axes.flat):

    im = ax.imshow(
        power_db[i],
        cmap="gray",
        vmin=vmin,
        vmax=vmax,
        aspect="equal"
    )

    images.append(im)

    ax.set_title(
        f"PD {i + 1}\n"
        f"Frames {i * 25 + 1}–{(i + 1) * 25}"
    )

    ax.set_xlabel("X")
    ax.set_ylabel("Z")

fig.colorbar(
    images[-1],
    ax=axes,
    label="Power (dB)"
)

slider_ax = fig.add_axes([0.20, 0.08, 0.60, 0.035])

brightness_slider = Slider(
    ax=slider_ax,
    label="Lower dB bound",
    valmin=-60,
    valmax=-10,
    valinit=-40,
    valstep=1
)


def update_brightness(value):

    for im in images:
        im.set_clim(
            vmin=value,
            vmax=0
        )

    fig.canvas.draw_idle()


brightness_slider.on_changed(update_brightness)

fig.suptitle(
    f"{BF_FILENAME} — Butterworth High-Pass Power Doppler\n"
    f"{ACQUISITION}",
    fontsize=16
)

plt.show(block=False)


# ==================================================
# ROI ANALYSIS
# ==================================================

print("\n========================================")
print("ROI ANALYSIS — COMPOSITE PD")
print("========================================")


# ==================================================
# ENTER ROI RADIUS
# ==================================================

radius = float(
    input("\nEnter ROI radius in pixels: ")
)

if radius <= 0:
    raise ValueError(
        "ROI radius must be greater than zero."
    )


# ==================================================
# DISPLAY COMPOSITE PD IMAGE FOR ROI SELECTION
# ==================================================

fig_roi, ax_roi = plt.subplots(figsize=(7, 7))

fig_roi.subplots_adjust(bottom=0.20)

roi_image = ax_roi.imshow(
    composite_db,
    cmap="gray",
    vmin=vmin,
    vmax=0,
    aspect="equal"
)

ax_roi.set_xlabel("X")
ax_roi.set_ylabel("Z")

ax_roi.set_title(
    "Composite PD — All 200 IQ Frames\n"
    "Click center of SIGNAL ROI"
)


# ==================================================
# COMPOSITE IMAGE BRIGHTNESS SLIDER
# ==================================================

roi_slider_ax = fig_roi.add_axes(
    [0.20, 0.07, 0.65, 0.035]
)

roi_brightness_slider = Slider(
    ax=roi_slider_ax,
    label="Lower dB bound",
    valmin=-60,
    valmax=-10,
    valinit=vmin,
    valstep=1
)


def update_roi_brightness(value):

    roi_image.set_clim(
        vmin=value,
        vmax=0
    )

    fig_roi.canvas.draw_idle()


roi_brightness_slider.on_changed(update_roi_brightness)

plt.show(block=False)


# ==================================================
# SELECT SIGNAL ROI
# ==================================================

signal_x, signal_z = select_point_on_axes(
    fig_roi,
    ax_roi,
    "\nClick the center of the SIGNAL ROI inside the image."
)

# signal_x = 27.69
# signal_z = 300.64


print(
    f"Signal ROI center: "
    f"X = {signal_x:.2f}, "
    f"Z = {signal_z:.2f}"
)


# ==================================================
# DRAW SIGNAL ROI
# ==================================================

signal_circle = plt.Circle(
    (signal_x, signal_z),
    radius,
    fill=False,
    color="yellow",
    linewidth=2,
    label="Signal ROI"
)

ax_roi.add_patch(signal_circle)

fig_roi.canvas.draw_idle()




# ==================================================
# USE HARDCODED BACKGROUND ROI
# ==================================================

background_x = 29
background_z = 330

print(
    f"Background ROI center: "
    f"X = {background_x:.2f}, "
    f"Z = {background_z:.2f}"
)

# Draw the background ROI on the composite image.
background_circle = plt.Circle(
    (background_x, background_z),
    radius,
    fill=False,
    color="cyan",
    linewidth=2,
    label="Background ROI"
)

ax_roi.add_patch(background_circle)

ax_roi.set_title(
    "Composite PD — Signal and Background ROIs"
)

ax_roi.legend(loc="lower right")

fig_roi.canvas.draw_idle()

# ==================================================
# CREATE CIRCULAR ROI MASKS
# ==================================================

z_grid, x_grid = np.ogrid[:NZ, :NX]

signal_mask = (
    (x_grid - signal_x) ** 2
    +
    (z_grid - signal_z) ** 2
    <= radius ** 2
)

background_mask = (
    (x_grid - background_x) ** 2
    +
    (z_grid - background_z) ** 2
    <= radius ** 2
)


# ==================================================
# EXTRACT LINEAR POWER VALUES FROM COMPOSITE IMAGE
# ==================================================

signal_values = composite_power[signal_mask]

background_values = composite_power[background_mask]


# ==================================================
# COMPUTE ROI STATISTICS
# ==================================================

usignal = np.mean(signal_values)
stdsignal = np.std(signal_values)

ubackground = np.mean(background_values)
stdb = np.std(background_values)


# ==================================================
# COMPUTE SNR
# ==================================================

# Retains the SNR definition used in the original script.
SNRdB = 20 * np.log10(
    usignal / stdb
)


# ==================================================
# COMPUTE CNR
# ==================================================

CNRdB = 20 * np.log10(
    np.abs(usignal - ubackground)
    /
    np.sqrt(
        (stdsignal ** 2 + stdb ** 2) / 2
    )
)


# ==================================================
# PRINT ROI RESULTS
# ==================================================

print("\n========================================")
print("ROI RESULTS — COMPOSITE PD")
print("========================================")

print("\nSignal ROI")
print("----------------------------------------")
print(f"Center X:      {signal_x:.2f}")
print(f"Center Z:      {signal_z:.2f}")
print(f"Radius:        {radius:.2f} pixels")
print(f"Pixels:        {signal_values.size}")
print(f"Mean:          {usignal:.6g}")
print(f"Std:           {stdsignal:.6g}")

print("\nBackground ROI")
print("----------------------------------------")
print(f"Center X:      {background_x:.2f}")
print(f"Center Z:      {background_z:.2f}")
print(f"Radius:        {radius:.2f} pixels")
print(f"Pixels:        {background_values.size}")
print(f"Mean:          {ubackground:.6g}")
print(f"Std:           {stdb:.6g}")

print("\nImage quality")
print("----------------------------------------")
print(f"SNR:           {SNRdB:.3f} dB")
print(f"CNR:           {CNRdB:.3f} dB")

print("========================================")


# ==================================================
# SAVE COMPOSITE PD IMAGE WITH SNR AND CNR
# ==================================================

if Save:

    save_fig, save_ax = plt.subplots(figsize=(7, 7))

    save_ax.imshow(
        composite_db,
        cmap="gray",
        vmin=-60,
        vmax=0,
        aspect="equal"
    )

    # Draw the signal and background ROIs.
    save_ax.add_patch(
        plt.Circle(
            (signal_x, signal_z),
            radius,
            fill=False,
            color="yellow",
            linewidth=2,
            label="Signal ROI"
        )
    )

    save_ax.add_patch(
        plt.Circle(
            (background_x, background_z),
            radius,
            fill=False,
            color="cyan",
            linewidth=2,
            label="Background ROI"
        )
    )

    save_ax.set_xlabel("X")
    save_ax.set_ylabel("Z")

    save_ax.text(
        0.03,
        0.97,
        f"SNR: {SNRdB:.3f} dB\n"
        f"CNR: {CNRdB:.3f} dB",
        transform=save_ax.transAxes,
        va="top",
        ha="left",
        color="white",
        fontsize=12,
        bbox=dict(
            facecolor="black",
            alpha=0.75,
            edgecolor="white"
        )
    )

    save_ax.set_title(
        f"Composite PD (200 IQ frames)\n{ACQUISITION}"
    )

    save_ax.legend(loc="lower right")

    save_fig.tight_layout()

    save_path = (
        OUTPUT_DIR
        / f"{DATE}_{ACQUISITION}.png"
    )

    save_fig.savefig(
        save_path,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(save_fig)

    print(f"\nSaved composite PD image: {save_path}")


# ==================================================
# KEEP WINDOWS OPEN
# ==================================================

plt.show()