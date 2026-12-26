"""Build the PDF manual docs/GNSS-Lab-Manual.pdf.

The manual is written as HTML and printed to PDF with Qt (QTextDocument and
QPdfWriter) – no extra package is needed. Screenshots of the user interface
come from tools/manual_screenshots.py:

    gnsslab synth demo.bin --locator JO31jf --duration 45 --count 8 --seed 2
    python tools/manual_screenshots.py demo.bin shots
    python tools/make_manual.py shots [docs/GNSS-Lab-Manual.pdf]
"""

import datetime
import html
import os
import sys

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6 import QtCore, QtGui, QtWidgets  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from gnsslab import __version__  # noqa: E402

BLUE = "#1f4e79"
CSS = f"""
body {{ font-family: 'Helvetica Neue', Helvetica, Arial, sans-serif; font-size: 10pt;
       color: #222; }}
h1 {{ font-size: 20pt; color: {BLUE}; margin-top: 0; }}
h2 {{ font-size: 14pt; color: {BLUE}; margin-top: 14pt; }}
h3 {{ font-size: 11.5pt; color: {BLUE}; margin-top: 10pt; }}
p {{ margin-top: 3pt; margin-bottom: 5pt; }}
code, pre {{ font-family: Menlo, 'DejaVu Sans Mono', Consolas, monospace; font-size: 8.5pt; }}
pre {{ background-color: #f3f5f7; }}
table.t {{ border-collapse: collapse; margin-top: 4pt; margin-bottom: 8pt; }}
table.t td, table.t th {{ border: 1px solid #b8c4d0; padding: 3px 5px; vertical-align: top; }}
table.t th {{ background-color: #e4ecf4; text-align: left; }}
.note {{ background-color: #fff4e0; }}
.warn {{ background-color: #fde8e8; }}
.small {{ font-size: 8.5pt; color: #555; }}
"""


def esc(s: str) -> str:
    return html.escape(s, quote=False)


def table(head, rows, widths=None) -> str:
    w = widths or [None] * len(head)
    out = ['<table class="t" width="100%" cellspacing="0" cellpadding="3">', "<tr>"]
    for h, x in zip(head, w):
        out.append(f'<th{f" width={chr(34)}{x}%{chr(34)}" if x else ""}>{h}</th>')
    out.append("</tr>")
    for r in rows:
        out.append("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>")
    out.append("</table>")
    return "".join(out)


def box(text: str, kind: str = "note") -> str:
    return (f'<table class="t {kind}" width="100%" cellspacing="0" cellpadding="6">'
            f"<tr><td>{text}</td></tr></table>")


def pre(text: str) -> str:
    return f"<pre>{esc(text.strip())}</pre>"


def c(text: str) -> str:
    return f"<code>{esc(text)}</code>"


PAGE = '<p style="page-break-before: always;"></p>'


TEXT_W = 490          # width of the text column [pt] (A4 minus 2 × 18 mm)


def figure(shots: str, name: str, caption: str, width: int = TEXT_W) -> str:
    path = os.path.join(shots, name)
    if not os.path.exists(path):
        return f'<p class="small">[screenshot {esc(name)} missing]</p>'
    return (f'<p align="center"><img src="shot:{name}" width="{width}"></p>'
            f'<p class="small" align="center">{caption}</p>')


def content(shots: str) -> str:
    today = datetime.date.today().strftime("%d %B %Y")
    s = []
    a = s.append

    # ---------------------------------------------------------------- title
    a(f"""
<p>&nbsp;</p><p>&nbsp;</p>
<h1 align="center" style="font-size: 30pt;">GNSS-Lab</h1>
<p align="center" style="font-size: 15pt; color: {BLUE};">User manual</p>
<p align="center">GNSS software receiver for HackRF One IQ data<br>
GPS L1 C/A · Galileo E1 · BeiDou B1C/B1I · GLONASS L1OF/L2OF · GPS L2C/L5 · Galileo E5a/E5b/E6 · BeiDou B2a/B2b/B3I<br>live operation · two HackRFs · jamming and spoofing guard · OSNMA · aircraft as GNSS observers</p>
<p align="center" class="small">Version {__version__} · {today}</p>
<p>&nbsp;</p>
""")
    a(box("<b>Experimental software.</b> GNSS-Lab is an experimental learning project, "
          "not a finished product. Results – positions, times, jamming and spoofing "
          "warnings, OSNMA authentication – can be wrong and must not be relied on for "
          "navigation, timing or any safety-related purpose. Interfaces and file formats "
          "may change at any time.", "warn"))
    a("<p></p>")
    a(box("<b>Receive only.</b> GNSS-Lab only receives. The HackRF is used exclusively "
          f"with {c('hackrf_transfer -r')}. Synthetic GNSS, jamming and spoofing signals "
          "are written to files only and must <b>never</b> be transmitted – transmitting "
          "on GNSS frequencies is illegal and endangers others.", "warn"))
    a(f"""<p>&nbsp;</p>
<p align="center" class="small">Copyright Stefan Junger · <a href="https://j-lab.io/">https://j-lab.io/</a><br>
License: GNU General Public License v3.0 or later (GPL-3.0-or-later)<br>
Source code: <a href="https://github.com/sjunger/GNSS-Lab">https://github.com/sjunger/GNSS-Lab</a></p>
""")

    # ---------------------------------------------------------------- contents
    chapters = ["Introduction", "Requirements", "Installation and start", "Quick start",
                "The user interface", "Command line", "Live operation",
                "Guard against jamming and spoofing", "Galileo and OSNMA", "EGNOS (SBAS)",
                "Files and folders", "Troubleshooting", "Further reading and licence"]
    half = (len(chapters) + 1) // 2
    cols = ["<br>".join(f"{i + 1}. {chapters[i]}" for i in rng)
            for rng in (range(half), range(half, len(chapters)))]
    a(PAGE + "<h2>Contents</h2><table width='100%' cellpadding='0'><tr>"
      f"<td width='50%' valign='top'>{cols[0]}</td>"
      f"<td width='50%' valign='top'>{cols[1]}</td></tr></table>")

    # ---------------------------------------------------------------- 1
    a("<h2>1 Introduction</h2>")
    a("<p>GNSS-Lab is a GNSS receiver written in Python. It processes raw IQ samples "
      "recorded with a <b>HackRF One</b> – from the search for satellites to your own "
      "position – and it does so step by step: every stage of a satellite receiver is "
      "its own module that can be run, visualised and checked on its own – also with "
      "synthetic test signals, without any hardware. Every stage is available in the "
      "user interface (one tab per stage) and on the command line (" + c("gnsslab") +
      ").</p>")
    a(table(["Stage", "What happens", "Command"], [
        ["–", "Record with the HackRF, check level and spectrum", c("record") + ", " + c("info")],
        ["1", "Acquisition: which satellites are there, Doppler, code phase", c("acq")],
        ["2", "Tracking: follow code and carrier (DLL, FLL/PLL), bits, C/N0", c("track")],
        ["3", "Navigation message: time, ephemeris, clock correction", c("nav")],
        ["4", "Position: pseudoranges, corrections, DOP, Maidenhead locator", c("pos")],
        ["5", "Live operation: continuous processing, a position every second", c("live")],
        ["6A", "Guard against jamming and spoofing", c("guard")],
        ["6B", "Galileo E1 incl. OSNMA authentication", c("--system galileo|both")],
        ["6C", "Accuracy: Doppler velocity, carrier smoothing, Kalman filter", c("--solver")],
        ["6D", "EGNOS (SBAS) corrections, also live", c("sbas") + ", " + c("--sbas")],
        ["7", "BeiDou B1C with the B-CNAV1 message, also live; BeiDou B1I from a "
              "wideband recording", c("--system beidou|all") + ", " + c("--b1i")],
        ["8", "Space weather as context and for weighting; own ionosphere measurements",
              c("spaceweather") + ", " + c("iono")],
        ["9", "GLONASS L1OF on its own band: GLONASS-only position, also live",
              c("record --glonass") + ", " + c("--system glonass")],
        ["10", "L5 band (1176.45 MHz): GPS L5, Galileo E5a and BeiDou B2a – each alone "
               "or jointly from one band recording, also live",
              c("record --band l5") + ", " + c("--system l5+e5a+b2a")],
        ["11", "Aircraft as GNSS observers: online ADS-B data of the region as a "
               "regional jamming and spoofing indicator for the guard",
              c("adsb") + ", " + c("live --adsb")],
        ["12", "Satellite status from the signal and from the operators (NAVCEN, GSC): "
               "info file, comparison as a spoofing hint",
              c("satstatus") + ", " + c("live --satstatus-online")],
        ["13", "Fixed antenna and second band: two guard checks found with a real "
               "spoofing attack – a fixed antenna must not move away from its anchor or "
               "drift; positions of a second band of the same antenna must agree",
              c("live --stationary") + ", " + c("guard --second-band")],
        ["14", "E5b band (1207.14 MHz): Galileo E5b and BeiDou B2b, each alone or "
               "jointly, also live",
              c("record --band e5b") + ", " + c("--system e5b+b2b")],
        ["15", "GPS L2C (1227.60 MHz), also live",
              c("record --band l2") + ", " + c("--system l2c")],
        ["16", "Two HackRFs at the same time, each on its own band (e.g. L2C and L1/E1), "
               "one position from both; free-running clocks tied by the signals or a "
               "common clock; guard compares a satellite on two bands",
              c("pos A --second B") + ", " + c("live --second-system") + ", tab 6"],
        ["17", "Galileo E6 (1278.75 MHz) and the High Accuracy Service: HAS corrections "
               "(orbit, clock, code biases) received on E6 and applied to the L1/E1 "
               "position, also live from a second HackRF",
              c("record --band e6") + ", " + c("has") + ", " + c("pos --has") + ", "
              + c("live --second-system e6")],
        ["18", "BeiDou PPP-B2b: the corrections of the BeiDou-3 GEOs in the E5b band "
               "(orbit, clock, code biases) – tested with synthetic signals only, the GEOs "
               "are not in view from Central Europe",
              c("pppb2b") + ", " + c("pos --pppb2b")],
        ["19", "BeiDou B3I (1268.52 MHz): messages D1 and D2 as on B1I, position, live, "
               "user interface; checked with real signals from four satellites",
              c("record --band b3") + ", " + c("--system b3i")],
        ["21", "GLONASS L2OF (G2, 1246 MHz): code and strings as on L1OF, position, live, "
               "user interface; checked with a real recording of four satellites",
              c("record --band g2") + ", " + c("--system g2")],
    ], [10, 60, 30]))

    # ---------------------------------------------------------------- 2
    a(PAGE + "<h2>2 Requirements</h2>")
    a(table(["Item", "Notes"], [
        ["HackRF One", "current firmware, <b>TCXO required</b> (e.g. PortaPack H2, "
                       "±0.5…2 ppm); a PortaPack must be in HackRF mode."],
        ["GNSS antenna", "active L1 antenna, 3.3 V from the HackRF bias tee (on by default), "
                         "e.g. Maswell active GNSS antenna or u-blox ANN-MB1-00. Clear view "
                         "of the sky – a window sill often sees only 3–6 satellites."],
        ["Computer", "macOS or Linux (Windows works but is less tested); "
                     "one CPU core per satellite channel helps."],
        ["Python", "3.9 or newer"],
        ["hackrf tools", c("hackrf_transfer") + " (macOS: " + c("brew install hackrf") +
         ", Debian/Ubuntu: " + c("sudo apt install hackrf") + ")"],
        ["Disk space", "4 MS/s × 2 bytes = 8 MB per second: 480 MB per minute of recording"],
    ], [22, 78]))
    a("<p>Without a HackRF everything except recording and live reception works with "
      "synthetic recordings (" + c("gnsslab synth") + ", <i>File → Generate test signal</i>).</p>")

    # ---------------------------------------------------------------- 3
    a("<h2>3 Installation and start</h2>")
    a("<p>Download or clone the source code from GitHub, then run the install script in "
      "the project folder. It creates a virtual environment " + c(".venv") + ", installs "
      "the packages (NumPy, SciPy, matplotlib, PySide6, pyqtgraph) and puts a "
      "<b>GNSS-Lab</b> icon on the desktop.</p>")
    a(pre("git clone https://github.com/sjunger/GNSS-Lab.git\ncd GNSS-Lab\n./install.sh"))
    a(table(["System", "Get Python", "Install", "Start"], [
        ["macOS", c("brew install python") + " or python.org", c("./install.sh"),
         "icon <i>GNSS-Lab</i> or " + c("./start.sh")],
        ["Linux", c("sudo apt install python3 python3-venv"), c("./install.sh"),
         "icon <i>GNSS-Lab</i> or " + c("./start.sh")],
        ["Windows", "python.org (tick “Add python.exe to PATH”)", c("install.bat"),
         "icon <i>GNSS-Lab</i> or " + c("start.bat")],
    ], [14, 36, 18, 32]))
    a("<p>Options of " + c("install.sh") + ": " + c("--no-gui") + " (command line only), " +
      c("--no-desktop") + " (no icon). Remove the icons with " +
      c(".venv/bin/python -m gnsslab.desktop --remove") + ". On Linux, if Qt reports a "
      "problem with the platform plugin “xcb”, install " +
      c("libxcb-cursor0 libxkbcommon-x11-0") + ".</p>")
    a("<p>The command line is available as " + c(".venv/bin/gnsslab") + " (or "
      + c("gnsslab") + " after activating the environment with "
      + c("source .venv/bin/activate") + "). Every command explains its options with "
      + c("--help") + ".</p>")

    # ---------------------------------------------------------------- 4
    a(PAGE + "<h2>4 Quick start</h2>")
    a("<h3>Without hardware</h3>")
    a("<ol><li>Start GNSS-Lab and choose <i>File → Generate test signal</i>. For a "
      "position choose a duration of at least 40 s.</li>"
      "<li>Go through the tabs from left to right and press the start button in each: "
      "<i>Satellite search</i>, <i>Tracking</i>, <i>Navigation</i>, <i>Position</i>.</li>"
      "<li>Each tab compares its result with the known content of the test signal.</li></ol>")
    a("<h3>With the HackRF</h3>")
    a("<ol><li>Connect antenna and HackRF, put the antenna outside or at a window "
      "with open sky.</li>"
      "<li>Tab <i>1 · Recording</i>: duration 60 s, <i>Start recording</i>. Afterwards "
      "the level should be around −35 … −15 dBFS.</li>"
      "<li>Tabs 2 to 5 as above. The first position needs ephemerides, which take "
      "about 30 s to arrive – hence a recording of at least 40 s.</li>"
      "<li>Or go directly to tab <i>6 · Live</i>, source <i>HackRF</i>, and press "
      "<i>Start</i>: positions appear after about 30–60 s.</li></ol>")
    a("<p>The same on the command line:</p>")
    a(pre("""gnsslab record gps_l1_60s.bin --duration 60   # receive only
gnsslab info gps_l1_60s.bin --plot              # level and spectrum
gnsslab acq  gps_l1_60s.bin --plot              # satellite search
gnsslab pos  gps_l1_60s.bin --system both       # GPS + Galileo position
gnsslab pos  gps_l1_60s.bin --system all        # GPS + Galileo + BeiDou
gnsslab live --system both                      # live with the HackRF"""))

    # ---------------------------------------------------------------- 5
    a(PAGE + "<h2>5 The user interface</h2>")
    a("<p>The window has a row with the recording (file, format, sample rate, centre "
      "frequency) at the top, eight tabs below and a log at the bottom. Plots can be "
      "enlarged by double-clicking. The program remembers its settings and the last "
      "file. A missing file is marked red. Menu <i>File</i>: open a recording, "
      "generate a test signal; menu <i>Help</i>: <i>About GNSS-Lab</i>.</p>")
    a("<h3>Tab 1 · Recording</h3>")
    a("<p>Records with the HackRF (duration, LNA and VGA gain, RF amplifier, antenna "
      "power) and checks a recording: level in dBFS, clipping, DC offset, spectrum. "
      "A good level for GNSS is −35 … −15 dBFS; a narrow peak in the spectrum can "
      "be an interferer.</p>")
    a(figure(shots, "tab1_recording.png", "Tab 1: level and spectrum of a recording"))
    a(PAGE + "<h3>Tab 2 · Satellite search</h3>")
    a("<p>Searches all PRNs (GPS 1–32, Galileo E01–E36, BeiDou C19–C58) over code phase "
      "and Doppler. "
      "Bar chart of the peak ratio per satellite, table with Doppler, code phase and "
      "C/N0, and the correlation surface of the selected satellite. The frequency "
      "offset of the receiver is estimated from the detections – or taken over from "
      "the clock drift of an earlier position fix.</p>")
    a(figure(shots, "tab2_search.png", "Tab 2: satellite search"))
    a(PAGE + "<h3>Tab 3 · Tracking</h3>")
    a("<p>Follows every satellite found with code and carrier loops. Overview of all "
      "channels (C/N0, Doppler, lock) and a detail view per channel: prompt correlator "
      "(bits), early/late, carrier phase.</p>")
    a(figure(shots, "tab3_tracking.png", "Tab 3: tracking"))
    a(PAGE + "<h3>Tab 4 · Navigation</h3>")
    a("<p>Decodes the navigation message: GPS subframes with parity, Galileo I/NAV pages "
      "with CRC, BeiDou B-CNAV1 frames with LDPC and CRC; time of week, week number, ephemeris and clock correction per "
      "satellite; for BeiDou also the BDGIM ionosphere, UTC, Earth orientation and almanacs.</p>")
    a(figure(shots, "tab4_navigation.png", "Tab 4: navigation message"))
    a(PAGE + "<h3>Tab 5 · Position</h3>")
    a("<p>Computes positions over the recording: latitude, longitude, height, "
      "Maidenhead locator, DOP, sky view, residuals, velocity, receiver clock and a "
      "plausibility check against the reference locator (setting <i>reference</i>). "
      "The height is shown above sea level and above the ellipsoid (geoid model EGM96, "
      "worldwide). With an <i>exact position</i> the radar view shows the deviation; "
      "beside it one selects what its height refers to. "
      "Solver: Kalman filter with carrier smoothing (default) or single epochs.</p>")
    a(figure(shots, "tab5_position.png", "Tab 5: position"))
    a(PAGE + "<h3>Tab 6 · Live</h3>")
    a("<p>Continuous reception from the HackRF – or replay of a recording – with "
      "channel list, sky view and a position every second. Systems: GPS, Galileo, "
      "BeiDou or a combination. The column <i>OSNMA/EGNOS</i> shows per Galileo satellite whether its "
      "ephemeris and clock are authenticated (green), a tag was wrong (red) or the "
      "operator sent the OSNMA alert (orange); for GPS satellites it shows "
      "<i>EGNOS</i> when an EGNOS correction applies (check box <i>EGNOS</i>, chapter 10). The guard shows its traffic light and the table of all "
      "checks (chapter 8). Optionally the raw data are captured to a file. The plots on "
      "the right: <i>Cloud</i> (positions around their mean), <i>Radar</i> (deviation from "
      "the exact position of tab 5), <i>BeiDou D2</i> (GEO corrections, wideband) and "
      "<i>Aircraft</i> (stage 11, check box <i>Aircraft (online)</i>) and <i>Satellite "
      "status</i> (stage 12: health in the signal and, with <i>Operator status (online)</i>, "
      "at the operators). Double click "
      "enlarges a plot; the positions of the splitters are kept. The third row of "
      "options adds a <i>Second HackRF</i> (stage 16, chapter 7): its band, its serial "
      "number (for a replay its recording), <i>Common clock (sync)</i> and "
      "<i>Ionosphere-free</i>; its satellites appear with “(B)”, also in the live pages "
      "of tabs 2–4. Its last band, "
      "<i>E6 band: Galileo HAS corrections</i> (stage 17), makes it a source of HAS "
      "corrections: satellites that use them show <i>HAS</i> in the OSNMA/EGNOS "
      "column.</p>")
    a(figure(shots, "tab6_live.png", "Tab 6: live operation (replay of a synthetic recording)"))
    a(PAGE + "<h3>Tabs 2–5 during a live run</h3>")
    a("<p>With the first live run tabs 2–5 get a switch <i>Recording | Live</i>. The live "
      "page shows this step of the running receiver: the newest search result of every "
      "satellite and the list of searches (tab 2), C/N0, Doppler and lock of all channels "
      "and the correlator values of the chosen one (tab 3), the messages decoded in the "
      "last minute with the ephemeris of the chosen satellite (tab 4), and the course of "
      "position, residuals, satellites and PDOP over 10 minutes (tab 5). The results of "
      "the recording stay on the page <i>Recording</i>.</p>")
    a(figure(shots, "tab4_navigation_live.png", "Tab 4 during a live run"))
    a(PAGE + "<h3>Tab 7 · Aircraft</h3>")
    a("<p>Own reception of aircraft (ADS-B, 1090 MHz; stage 20) with a HackRF of its own and an "
      "antenna for 1090 MHz, or from a recording with 4 MS/s: a map with the paths, and a table "
      "with height, speed and the quality each aircraft reports for its GNSS (NIC/NACp). "
      "<i>Save paths</i> writes them as KML. While it runs, the guard of tab 6 uses what is "
      "received here. Checked with synthetic signals so far.</p>")
    a("<h3>Tab 8 · Sky forecast</h3>")
    a("<p>Shows when a live run is worthwhile: number of satellites and geometry (PDOP, the lower "
      "the better) of the next hours and the sky at the time chosen with the slider. It uses the "
      "almanacs of earlier live runs and the reference locator of tab 5, no internet. Behind a "
      "window enter the part of the sky it faces as azimuths, clockwise: 180° to 360° is the west, "
      "270° to 90° the north. Walls and trees are not known to it, and older GPS satellites send "
      "no L5 or L2C. On the command line: " + c("gnsslab sky") + ".</p>")
    a(figure(shots, "tab8_sky.png", "Tab 8: sky forecast for GLONASS at a window to the west"))

    # ---------------------------------------------------------------- 6
    a(PAGE + "<h2>6 Command line</h2>")
    a("<p>" + c("gnsslab COMMAND [options] FILE") + " – the most important options per "
      "command; " + c("gnsslab COMMAND --help") + " lists all of them. Common to the "
      "processing commands: " + c("--fs") + " (sample rate, default 4e6), " + c("--format") +
      " (int8 for the HackRF, uint8, int16, float32), " + c("--fc") + " (centre "
      "frequency, default 1575.42 MHz), " + c("--system gps|galileo|beidou|both|all|glonass|l5|e5a|b2a|e5b|b2b|l2c") +
      " (both = GPS + Galileo, all = GPS + Galileo + BeiDou, glonass = a GLONASS band "
      "file, l5/e5a/b2a = the systems of an L5 band file, combinable with + such as "
      + c("l5+e5a+b2a") + ", and " + c("e5b+b2b") + " for an E5b band file, l2c = a GPS L2C file; for the band files the sample rate is read from the file's "
      "description).</p>")
    cmds = [
        ("record FILE", "record with the HackRF (receive only)",
         "--duration, --lna, --vga, --amp, --no-antenna-power, --bandwidth, --wide, "
         "--glonass, --band l5, --overwrite"),
        ("spaceweather [fetch|status|import]", "stage 8: space weather (Kp, solar wind, X-rays)",
         "--time UTC, --recording FILE, --dir, --json"),
        ("iono FILE", "stage 8: measure the ionosphere: S4, ΔTEC/ROTI, B1C/B1I pair",
         "--system, --b1i FILE, --skip, --duration, --plot, --json"),
        ("split FILE", "wideband recording (--wide) → L1 and B1I band files at 4 MS/s; "
         "finds and fills dropped samples", "--overwrite, --output-dir, --no-gap-check"),
        ("gaps FILE", "dropped samples (hackrf_transfer overruns): find, fill",
         "--repair OUT, --json"),
        ("info FILE", "level, clipping, DC and spectrum", "--plot, --save PNG, --section"),
        ("synth FILE", "synthetic recording (file only)",
         "--duration, --locator, --count, --galileo N, --beidou N, --sat, --jammer, --spoofer, "
         "--seed, --glonass, --l5, --e5a, --b2a"),
        ("acq FILE", "stage 1: satellite search",
         "--ms, --doppler, --refine MS, --prn, --json, --plot, --surface PRN"),
        ("track FILE", "stage 2: tracking",
         "--acq JSON, --prn, --duration, --bn-pll, --npz FILE, --plot, --channel PRN"),
        ("trackplot NPZ", "show saved tracking results", "--channel PRN"),
        ("nav FILE", "stage 3: navigation message (Galileo with OSNMA)",
         "--tracks NPZ, --json, --plot, --no-osnma, --osnma-dir DIR, --osnma-log FILE, "
         "--system b1i"),
        ("pos FILE", "stage 4: position",
         "--solver ekf|ls, --no-smoothing, --dynamics, --isb, --reference, --plot, --sbas, "
         "--sbas-ranging, --b1i FILE, --klobuchar"),
        ("sbas FILE", "stage 6D: EGNOS/SBAS messages and corrections",
         "--duration, --doppler HZ, --messages"),
        ("live", "stage 5: live operation or replay",
         "--file, --speed, --capture BIN, --duration, --system, --no-guard, --no-osnma, "
         "--sbas, --sbas-ranging, --adsb, --osnma-log FILE, --satstatus-online, "
         "--satstatus-file FILE"),
        ("satstatus", "stage 12: satellite status of the operators (NAVCEN, GSC)",
         "--system, --all, --max-age S, --json"),
        ("sky", "sky forecast from the stored almanacs: satellites, PDOP, best times",
         "--system, --locator, --hours, --step, --mask, --azimuth FROM-TO, --pdop, --json"),
        ("aircraft", "stage 20: own reception of aircraft (1090 MHz)",
         "--duration, --serial, --lna, --vga, --place, --capture FILE, --kml FILE, --json"),
        ("adsb", "stage 11: aircraft GNSS quality of a region (online ADS-B data)",
         "--locator, --center LAT,LON, --radius NM, --source, --list, --json"),
        ("guard FILE", "stage 6A: check a recording for jamming and spoofing",
         "--start-time, --reference, --cache, --save PNG, --json"),
    ]
    a(table(["Command", "Purpose", "Important options"],
            [[c(x), esc(y), c(z)] for x, y, z in cmds], [20, 32, 48]))
    a("<h3>Examples</h3>")
    a(pre("""# test scenarios – files only, never transmit
gnsslab synth jam.bin --locator JO31jf --fs 2M --duration 20 \\
    --jammer cw:25:200k:12
gnsslab synth spoof.bin --locator JO31jf --fs 2M --duration 20 \\
    --spoofer JO31nr:0:48:60
gnsslab guard spoof.bin --fs 2M"""))

    # ---------------------------------------------------------------- 7
    a("<h2>7 Live operation</h2>")
    a("<p>" + c("gnsslab live") + " (or tab 6) reads the HackRF continuously through "
      + c("hackrf_transfer -r -") + " and processes the samples as they come in: "
      "satellite searches alternate between the systems, every satellite found gets "
      "a tracking channel, the navigation data are collected, and once four satellites "
      "have time and ephemeris a position is computed every second.</p>")
    a(table(["Feature", "Description"], [
        ["Ephemeris cache", "ephemerides of earlier runs (used ±2 h around their "
                            "reference time) allow a position before new ones have "
                            "arrived; stored in the data folder"],
        ["Stored clock drift", "the receiver clock drift of the last good fix gives the "
                               "frequency offset for the next search; only fixes with PDOP "
                               "&lt; 10 are stored; " + c("--no-stored-drift") + " switches it off"],
        ["Replay", c("--file REC") + " instead of the HackRF; " + c("--speed 0") +
         " as fast as possible"],
        ["Capture", c("--capture BIN") + " writes the raw data at the same time"],
        ["Status line", "level, compute load, channels (* = used), position, PDOP, UTC, "
                        "speed, guard"],
        ["Bridging", "after 20 s of full epochs the Kalman filter continues for up to "
                     "60 s with three satellites"],
        ["Guard summary", "at the end of a run every guard check: level, how often it was "
                          "evaluated, the highest finding; also in " + c("--json")],
    ], [22, 78]))
    a("<h3>Two HackRFs (stage 16)</h3>")
    a("<p>Two HackRFs receive two bands at the same time – for example GPS L2C on a "
      "multi-band antenna and GPS L1 with Galileo E1 on another – and give one position "
      "from both. Each HackRF has its own crystal; GNSS-Lab ties the second stream to "
      "the first by the signals themselves (start offset and crystal difference, "
      "re-estimated over 60 s), so no cable is needed. What the tie leaves is estimated "
      "in every epoch. With " + c("--sync") + " the two HackRFs share one clock "
      "(CLKOUT → CLKIN) and only the start offset is estimated. " + c("--iono-free")
      + " turns a GPS satellite received on L1 and on L2C/L5 into one ionosphere-free "
      "measurement (about 3× the noise – worth it only with a clear sky). The clock "
      "drift is stored per HackRF (serial number).</p>")
    a(pre("""gnsslab live --system l2c --serial 2e517453 \\
    --second-system both --second-serial 2f566163     # live, two HackRFs
gnsslab pos a_l2.bin --system l2c --fc 1227.6e6 \\
    --second b_l1.bin --second-system both            # two recordings"""))
    a("<h3>HAS corrections from a second HackRF (stage 17)</h3>")
    a("<p>With " + c("--second-system e6") + " the second HackRF receives Galileo E6 at "
      "6 MS/s with a multi-band antenna and collects the High Accuracy Service "
      "messages: clock corrections every 10 s, orbit corrections and code biases every "
      "50 s, for about 25 GPS and 24 Galileo satellites. The first HackRF's position "
      "(GPS L1 C/A, Galileo E1/E5b) applies them as soon as the first clock correction "
      "is there; the end of the run tells how many messages came and how many "
      "measurements were corrected. HAS is free and needs no registration; corrections "
      "of decimetres matter only with a clear sky – indoors the code noise of a few "
      "metres hides them.</p>")
    a(pre("""gnsslab live --system both --serial 2f566163 \\
    --second-system e6 --second-serial 2e517453       # live, HAS from E6"""))
    a(box("A first position needs about 30 s of navigation data per satellite. With a "
          "poor view of the sky it takes minutes and is less accurate."))

    # ---------------------------------------------------------------- 8
    a(PAGE + "<h2>8 Guard against jamming and spoofing</h2>")
    a("<p>The guard assesses continuously whether what is received fits genuine "
      "satellite signals. Each check is <i>normal</i>, <i>suspicious</i> or "
      "<i>alarm</i>; the traffic light shows the worst. No single check proves an "
      "attack – shadowing lowers C/N0, multipath shifts the position. Only several "
      "suspicious checks together form a picture.</p>")
    a(table(["Check", "What it looks at"], [
        ["Level", "total power rises (broadband jammer)"],
        ["Spectrum", "a new narrow line (continuous-wave interferer)"],
        ["Common C/N0", "C/N0 of all satellites drops at the same time"],
        ["Satellite losses", "several satellites lost within a short time"],
        ["Double peaks", "second correlation peak of the same PRN"],
        ["C/N0 pattern", "signals too strong or all equally strong (one transmitter)"],
        ["Distance to reference", "position far from the reference locator"],
        ["Position jump", "position jumps (limit grows with PDOP)"],
        ["Receiver clock", "jump in the receiver clock error"],
        ["Doppler/orbit", "Dopplers do not fit position and orbits"],
        ["Time/computer clock", "GNSS time deviates from the computer clock"],
        ["Ephemeris", "received ephemeris contradicts the cache or no real orbit"],
        ["OSNMA", "Galileo TESLA key, root key signature or tags are wrong"],
        ["Aircraft GNSS (ADS-B)", "stage 11, online: share of aircraft in the region whose "
         "NIC/NACp report degraded or lost GNSS (regional jamming)"],
        ["Aircraft positions (ADS-B)", "stage 11, online: aircraft positions that cannot be "
         "genuine – far from the last good fix, several at one point, jumps"],
        ["Operator status", "stage 12, online: healthy in its own message, but not usable for "
         "its operator (NAVCEN, GSC) – suspicious at most"],
        ["Stationary antenna", "stage 13, with <i>Fixed antenna</i>: the position moves away "
         "from its anchor (30 / 60 m) or drifts (0.5 / 1.5 m/s)"],
        ["Second band", "stage 13, " + c("guard --second-band") + ": the position differs "
         "from the one of a second band of the same antenna (20 / 50 m)"],
        ["Same satellite, two bands", "stage 16, two HackRFs: a GPS satellite on L1 and on "
         "L2C/L5 disagrees in range (40 / 100 m) or range rate (8 / 20 m/s) – a spoofer of "
         "one band has to match the other"],
    ], [26, 74]))
    a(PAGE + "<p><b>Aircraft as GNSS observers (stage 11).</b> With the check box <i>Aircraft "
      "(online)</i> in tab 6 or " + c("gnsslab live --adsb") + " GNSS-Lab asks the "
      "community network adsb.lol every 5 minutes for the aircraft within 150 NM. Every "
      "aircraft broadcasts in ADS-B how good its own GNSS position is (NIC, NACp); under "
      "jamming these values fall, and aircraft at 10 km height see jammers from hundreds "
      "of kilometres. The two aircraft checks describe the region, not your receiver: "
      "alone they turn the light orange at most, marked <i>(aircraft in the region)</i>. "
      "Own checks and aircraft together point to regional jamming; only the own checks "
      "point to a local cause. The query needs internet and sends a point rounded to "
      "0.5° (about 55 km) – nothing else; the function is off by default and works live "
      "with the HackRF only. The tab <i>Aircraft</i> next to the radar shows the map. "
      + c("gnsslab adsb --locator XX99 --list") + " makes one query on the command line. "
      "Aircraft data © adsb.lol contributors, ODbL.</p>")
    a("<p><b>Satellite status (stage 12).</b> Live, GNSS-Lab writes the health flags of "
      "every satellite – from its own message, else from the almanac – every minute to "
      + c("satstatus.json") + " and " + c("satstatus.txt") + " in the data folder. With the "
      "check box <i>Operator status (online)</i> or " + c("gnsslab live --satstatus-online")
      + " it also reads the status pages of NAVCEN (GPS) and the GSC (Galileo) at most once "
      "an hour and compares: a satellite healthy in its signal but not usable for its "
      "operator turns the check <i>Operator status</i> orange. " + c("gnsslab satstatus")
      + " lists the satellites the operators do not use. BeiDou: signal only.</p>")
    a("<p>" + c("gnsslab guard FILE") + " checks a recording afterwards and prints the "
      "table; " + c("--start-time") + " enables the time check for recordings whose "
      "start time is not in the file name.</p>")

    # ---------------------------------------------------------------- 9
    a(PAGE + "<h2>9 Galileo and OSNMA</h2>")
    a("<p>With " + c("--system galileo") + " or " + c("both") + " (tab 6: <i>Systems</i>) "
      "GNSS-Lab also receives Galileo E1: acquisition with the BOC(1,1) codes, tracking "
      "on the pilot, I/NAV message with Viterbi decoding and CRC, and a common position "
      "with a GPS–Galileo receiver bias. BeiDou B1C (" + c("--system all") + ") gets its "
      "own GPS–BeiDou bias and its own ionosphere model (BDGIM).</p>")
    a("<p><b>BeiDou B1I.</b> B1I lies on 1561.098 MHz, outside the 4 MS/s band around L1. "
      + c("gnsslab record FILE --wide") + " records 20 MS/s at 1568.259 MHz with a 20 MHz "
      "filter (40 MB/s, 9.6 GB for 4 minutes); " + c("gnsslab split FILE") + " cuts it into "
      + c("FILE_l1.bin") + " and " + c("FILE_b1i.bin") + " with a common sample clock. "
      + c("gnsslab pos FILE_l1.bin --system all --b1i FILE_b1i.bin") + " then adds the B1I "
      "satellites (shown as C30i) with a third receiver bias, GPS–B1I. B1I works on files; "
      "the live mode stays at 4 MS/s.</p>")
    a("<p><b>GLONASS L1OF.</b> GLONASS sends on 14 frequency channels between 1598 and "
      "1606 MHz, outside both bands above. " + c("gnsslab record FILE --glonass") +
      " records 10 MS/s at 1601.71875 MHz with a 9 MHz filter (20 MB/s); "
      + c("gnsslab pos FILE --system glonass") + " computes a GLONASS-only position, "
      + c("gnsslab live --system glonass") + " does the same live (in tab 6: system "
      "<i>GLONASS (own band)</i>). Satellites are named after their frequency channel, "
      "R-07 … R+06. Built and tested with synthetic signals; GPS and GLONASS at the same "
      "time would need a second HackRF.</p>")
    a("<p><b>L5 band: GPS L5, Galileo E5a, BeiDou B2a.</b> The three signals share the "
      "carrier 1176.45 MHz and ten times the chip rate of L1 C/A (10.23 Mchip/s). "
      + c("gnsslab record FILE --band l5") + " records 20 MS/s there; "
      + c("gnsslab pos FILE --system l5+e5a+b2a") + " searches and tracks all three "
      "(the data components, with secondary-code symbol sync), decodes CNAV, F/NAV and "
      "B-CNAV2 and computes a joint position with the receiver biases L5–E5a and L5–B2a "
      "(shown as G13 L5, E08 E5a, C19 B2a). An ephemeris needs about 40 s of signal "
      "(B2a: about 20 s). " + c("gnsslab live --system l5+e5a+b2a") + " does the same "
      "live at 10 MS/s (in tab 6: one of the systems <i>L5 band</i>). "
      "So far tested with synthetic signals " + c("gnsslab synth FILE "
      "--l5 --e5a --b2a --locator JN58 --fs 10M") + ": the antenna used here covers only "
      "1561–1602 MHz, real L5 signals need a multi-band antenna (tested with a SparkFun SPK6618H).</p>")
    a("<p><b>E5b band: Galileo E5b, BeiDou B2b.</b> The same for the carrier 1207.14 MHz: "
      + c("gnsslab record FILE --band e5b") + ", then " + c("gnsslab pos FILE --system e5b+b2b")
      + "; live with " + c("gnsslab live --system e5b+b2b") + " or in tab 6 with one of the "
      "systems <i>E5b band</i>. Satellites are shown as E11 E5b and C25 B2b. A multi-"
      "band antenna is needed. Synthetic test file: " + c("gnsslab synth FILE --e5b --b2b --locator JN58 "
      "--fs 10M") + ".</p>")
    a("<p><b>GPS L2C.</b> " + c("gnsslab record FILE --band l2") + " (4 MS/s at 1227.60 MHz), "
      "then " + c("gnsslab pos FILE --system l2c") + "; live with " + c("gnsslab live --system l2c")
      + " or in tab 6 with the system <i>L2 band: GPS L2C</i>. Satellites are shown as G07 L2C. "
      "Only newer GPS satellites (Block IIR-M and later) send this signal, and a message lasts "
      "12 s: an ephemeris takes up to a minute. A multi-band antenna is needed. "
      "Synthetic test file: " + c("gnsslab synth FILE --l2c --locator JN58") + ".</p>")
    a("<p><b>Galileo E6 and HAS.</b> " + c("gnsslab record FILE --band e6") + " records "
      "12 MS/s at 1278.75 MHz (10 MHz filter); " + c("gnsslab has FILE") + " finds the "
      "satellites (E6-C pilot), decodes the C/NAV pages (Viterbi, CRC-24Q), puts the "
      "Reed-Solomon coded pages of several satellites together and reads the HAS "
      "message: mask, orbit, clock, code and phase biases. " + c("--json H.json")
      + " keeps them; " + c("gnsslab pos L1FILE --has H.json") + " applies them to a "
      "recording made at the same time (two HackRFs). A satellite is corrected only if "
      "the HAS orbit refers to the ephemeris in use and orbit and clock are still "
      "valid. The E6 codes are published by the EU for use in HAS software (source in "
      + c("e6codes.py") + "). A multi-band antenna is needed.</p>")
    a("<p><b>BeiDou PPP-B2b.</b> The BeiDou-3 GEO satellites send corrections of the "
      "orbits, clocks and code biases of BeiDou, GPS and Galileo satellites in the E5b band. "
      + c("gnsslab pppb2b FILE") + " searches an E5b recording for the GEOs, decodes the "
      "frames (the same LDPC code as B-CNAV3) and reads the messages; " + c("--json P.json")
      + " keeps them and " + c("gnsslab pos L1FILE --pppb2b P.json") + " applies them "
      "(GPS L1 C/A, BeiDou B1C, Galileo E1/E5b). The service is meant for China and its "
      "surroundings: from Central Europe only one GEO (C60) rises above the horizon, by "
      "about 2°, so this stage is tested with synthetic signals only.</p>")
    a("<p><b>BeiDou B3I.</b> " + c("gnsslab record FILE --band b3") + " records 20 MS/s at "
      "1268.52 MHz, " + c("gnsslab pos FILE --system b3i") + " gives the position and "
      + c("gnsslab live --system b3i") + " runs live at 10 MS/s. The satellites send the "
      "same messages as on B1I; the clock needs no group delay correction, because it "
      "refers to B3I. A multi-band antenna is needed. A first real recording gave a "
      "position with four satellites, a live run of ten minutes as well.</p>")
    a("<p><b>GLONASS G2.</b> " + c("gnsslab record FILE --band g2") + " records 10 MS/s at "
      "1245.78 MHz, " + c("gnsslab pos FILE --system g2") + " gives the position and "
      + c("gnsslab live --system g2") + " runs live. Code and messages are those of G1, only "
      "the carriers differ; the message also gives the delay between the two bands. "
      "Satellites are shown as R+03 G2. A multi-band antenna is needed. A first real "
      "recording gave a position with four satellites.</p>")
    a("<p><b>Search prediction.</b> Live, the receiver keeps the almanacs of all three "
      "systems in the ephemeris cache and searches only satellites above the horizon "
      "(every fourth search checks all PRNs; " + c("--no-predict") + " switches it off).</p>")
    a("<p><b>OSNMA</b> (Open Service Navigation Message Authentication) lets the receiver "
      "check that ephemeris and clock really come from the Galileo system. GNSS-Lab "
      "collects the 40 OSNMA bits of every page, assembles the root key message "
      "(DSM-KROOT), checks every TESLA key against it and verifies the tags over the "
      "navigation data. Results appear in " + c("gnsslab nav") + ", in the live log and "
      "as the guard check <i>OSNMA</i>.</p>")
    a(table(["Situation", "Meaning"], [
        ["“no OSNMA data”", "the satellites send an empty OSNMA field – not every "
                            "satellite transmits OSNMA at all times"],
        ["“root key not yet complete”", "the DSM-KROOT needs 7–14 blocks, one per 30 s "
                                        "per satellite: record 5 minutes or more"],
        ["“signature not checked”", "the public key from the GSC is missing; keys and "
                                    "tags are still checked against the root key"],
        ["“authenticated: E..”", "tags over ephemeris and clock of these satellites "
                                 "are correct"],
        ["“root key … from an earlier run”", "the root key of the last run was stored "
                                             "and checked again: tags are checked at once"],
        ["“OSNMA ALERT MESSAGE”", "the Galileo operator sent the alert (checked with the "
                                  "Merkle tree): do not rely on OSNMA for now"],
    ], [32, 68]))
    a("<p>To check the root key signature, register at the European GNSS Service Centre "
      "(<a href='https://www.gsc-europa.eu'>gsc-europa.eu</a>), download under <i>GSC "
      "Products → OSNMA</i> the public key (" + c(".crt") + " or " + c(".xml") +
      ") and the Merkle tree file, and copy them into the folder " +
      c("osnma") + " in the data folder (chapter 11) or give the folder with " +
      c("--osnma-dir") + ". GNSS-Lab creates the folder with a short README on first "
      "use; <i>File → OSNMA keys …</i> shows its path, the key files found, and opens "
      "it in the Finder. With the Merkle tree file, public keys sent by the "
      "satellites themselves (DSM-PKR) are verified and used as well. The folder lies "
      "in the data folder, which macOS does not empty (until December 2026 it was in "
      "the cache folder, which macOS clears when the disk is nearly full); a folder of "
      "your own can be given with " + c("GNSSLAB_OSNMA_DIR") + ".</p>")

    # ---------------------------------------------------------------- 10
    a(PAGE + "<h2>10 EGNOS (SBAS)</h2>")
    a("<p>EGNOS satellites are geostationary and transmit on L1 with C/A codes like GPS "
      "(PRN 120–148). Their messages (250 bit/s, one per second) carry corrections for "
      "the GPS satellites. GNSS-Lab finds and decodes them in the same recording and "
      "applies them to the position:</p>")
    a(pre("""gnsslab sbas rec.bin --doppler -500     # messages and corrections
gnsslab pos  rec.bin --sbas             # position with EGNOS corrections"""))
    a("<p>" + c("--doppler") + " is the receiver's frequency offset (a GEO satellite "
      "has almost no Doppler); without it the search covers ±6 kHz.</p>")
    a(table(["Message type", "Use"], [
        ["1 PRN mask", "which satellites the corrections belong to"],
        ["2–5 fast corrections", "added to the pseudorange (valid 18 s)"],
        ["24/25 long-term corrections", "satellite position and clock – only if the "
                                        "IODE matches the broadcast ephemeris"],
        ["0 do not use", "corrections are not used for 60 s (" + c("--sbas-test") +
                         " overrides)"],
        ["18/26 ionospheric grid", "slant delay at the pierce point instead of the "
                                   "broadcast model, for GPS and Galileo"],
        ["7/10 degradation", "in the error budget of the protection levels"],
        ["27 service regions", "δUDRE: σ<sub>UDRE</sub> is scaled at the user position"],
        ["9 GEO navigation", "SBAS satellite as an additional ranging source ("
                             + c("--sbas-ranging") + "), unless URA 15"],
        ["12 SBAS time", "SBAS network time − UTC and GPS time; shown by "
                         + c("gnsslab sbas") + ", corrects the GEO clock"],
    ], [32, 68]))
    a("<p>In live operation " + c("gnsslab live --sbas") + " or the check box "
      "<i>EGNOS</i> in tab 6 receives the SBAS satellites as well. A line "
      "<i>EGNOS</i> shows each of them, and the column <i>OSNMA/EGNOS</i> marks every GPS "
      "satellite whose correction applies.</p>")
    a("<p><b>Protection levels.</b> With EGNOS every position gets a horizontal and a "
      "vertical protection level (HPL, VPL, RTCA DO-229): a radius that, with the "
      "EGNOS error budget, contains the position error with very high probability. "
      "They are shown in the live tab, in the status line of " + c("gnsslab live") +
      " and summarised by " + c("gnsslab pos --sbas") + ". Only GPS satellites with "
      "an EGNOS correction count. The grid needs several minutes to arrive; until then "
      "the coarse broadcast ionosphere model is used and the radii are larger.</p>")

    # ---------------------------------------------------------------- 11
    a(PAGE + "<h2>11 Files and folders</h2>")
    a(table(["What", "macOS", "Linux", "Windows"], [
        ["Data folder", c("~/Library/Application Support/GNSS-Lab"), c("~/.local/share/gnsslab"),
         c("%LOCALAPPDATA%\\GNSS-Lab")],
        ["Ephemeris cache", c("ephemerides.json"), "same", "same"],
        ["Stored clock drift", c("drift.json"), "same", "same"],
        ["OSNMA key files, stored root key", c("osnma/"), "same", "same"],
        ["GUI settings", "system settings of <i>j-lab / GNSS-Lab</i>",
         c("~/.config/j-lab/"), "registry"],
    ], [22, 28, 25, 25]))
    a("<p>Recordings are plain interleaved IQ samples (HackRF: int8). A synthetic "
      "recording " + c("X.bin") + " has a companion " + c("X.bin.json") + " with its "
      "content; the processing commands compare their results with it automatically. "
      "Environment variables " + c("GNSSLAB_DRIFT_FILE") + " and " +
      c("GNSSLAB_OSNMA_DIR") + " override the paths.</p>")

    # ---------------------------------------------------------------- 12
    a("<h2>12 Troubleshooting</h2>")
    a(table(["Problem", "What to do"], [
        ["No satellites found", "check antenna power (bias tee), antenna position "
                                "(open sky), level −35 … −15 dBFS; without TCXO use " +
                                c("--doppler 40000")],
        ["Level too low / clipping", "change LNA (8 dB steps) or VGA gain; avoid the "
                                     "RF amplifier unless the antenna is passive"],
        ["No position from a recording", "record at least 40 s, better 60 s; at least "
                                         "four satellites must deliver complete ephemerides"],
        ["Position far off, PDOP high", "too few satellites or poor geometry – improve "
                                         "the view of the sky; use " + c("--system both")],
        ["Guard: spectrum suspicious", "a narrow line from a nearby device (USB, "
                                        "switching power supply) – move the antenna "
                                        "away from electronics"],
        ["Search uses a wrong frequency offset", "an old stored clock drift: run once "
                                                 "with " + c("--no-stored-drift")],
        ["Qt error “xcb” on Linux", c("sudo apt install libxcb-cursor0 libxkbcommon-x11-0")],
        ["HackRF busy", "only one program may use the HackRF – close SDR software"],
        ["EGNOS: no messages", "EGNOS satellites stand low in the south – the antenna "
                               "needs a view to the south"],
    ], [30, 70]))

    # ---------------------------------------------------------------- 13
    a(PAGE + "<h2>13 Further reading and licence</h2>")
    a("<p>The folder " + c("docs") + " describes every stage in detail, with the "
      "underlying theory, design decisions and test results:</p>")
    a(table(["Document", "Content"], [
        [c("stage1_acquisition.md"), "satellite search"],
        [c("stage2_tracking.md"), "tracking loops, bit synchronisation"],
        [c("stage3_navigation.md"), "GPS navigation message"],
        [c("stage4_position.md"), "position, corrections, plausibility"],
        [c("stage5_live.md"), "live operation"],
        [c("stage6_guard.md"), "guard against jamming and spoofing"],
        [c("stage6_accuracy.md"), "Kalman filter, carrier smoothing, velocity"],
        [c("stage6_galileo.md"), "Galileo E1, I/NAV, OSNMA"],
        [c("stage6_sbas.md"), "EGNOS / SBAS"],
        [c("stage7_beidou.md"), "BeiDou B1C, B-CNAV1, B1I, D1, wideband recording"],
        [c("sbas_message_types.md"), "SBAS message types: fields, EGNOS values"],
        [c("stage8_spaceweather.md"), "space weather: Kp, solar wind, flares"],
        [c("stage9_glonass.md"), "GLONASS L1OF: FDMA, strings, orbit integration"],
        [c("stage10_l5.md"), "L5 band: GPS L5 (CNAV), Galileo E5a (F/NAV), BeiDou B2a (B-CNAV2)"],
        [c("stage11_adsb.md"), "aircraft as GNSS observers: online ADS-B data for the guard"],
        [c("stage12_satstatus.md"), "satellite status: signal, operators (NAVCEN, GSC), info file"],
        [c("stage13_motion_bands.md"), "fixed antenna and second band: two guard checks from a real attack"],
        [c("stage14_e5b.md"), "E5b band: Galileo E5b (I/NAV), BeiDou B2b (B-CNAV3)"],
        [c("stage15_l2c.md"), "GPS L2C (CM/CL codes, CNAV)"],
        [c("stage16_two_hackrfs.md"), "two HackRFs, one position: tie, ionosphere-free, two-band guard check"],
        [c("stage17_e6.md"), "Galileo E6 and the High Accuracy Service (HAS): C/NAV, Reed-Solomon, corrections, live"],
        [c("stage18_pppb2b.md"), "BeiDou PPP-B2b: GEO codes, message types, corrections (synthetic only)"],
        [c("stage19_b3i.md"), "BeiDou B3I: codes, D1/D2, position, live, real recording"],
        [c("stage21_g2.md"), "GLONASS G2: carriers, clock, position, live, real recording"],
        [c("status.md"), "test status of all bands and modes: tested, synthetic, open"],
        [c("faq.md"), "FAQ: weather, ionosphere, reception set-up, accuracy"],
        [c("references.md"), "references: standards, literature, software"],
    ], [35, 65]))
    a("<p>GNSS-Lab is free software under the GNU General Public License v3.0 or later "
      "(see " + c("LICENSE") + "). It comes with no warranty. Copyright Stefan Junger · "
      "<a href=\"https://j-lab.io/\">https://j-lab.io/</a></p>")
    return "<html><body>" + "".join(s) + "</body></html>"


def build(shots: str, out: str) -> None:
    """Lay out the pages at the exact text area and print them one by one with
    a page number (QTextDocument.print_ would add its own 2 cm margins)."""
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])  # noqa: F841
    writer = QtGui.QPdfWriter(out)
    writer.setPageSize(QtGui.QPageSize(QtGui.QPageSize.A4))
    writer.setPageMargins(QtCore.QMarginsF(18, 16, 18, 12), QtGui.QPageLayout.Millimeter)
    writer.setResolution(300)
    writer.setTitle("GNSS-Lab – User manual")
    writer.setCreator("GNSS-Lab tools/make_manual.py")
    area = writer.pageLayout().paintRect(QtGui.QPageLayout.Point)     # in points
    footer = 22.0
    page = QtCore.QSizeF(area.width(), area.height() - footer)
    doc = QtGui.QTextDocument()
    doc.setDefaultStyleSheet(CSS)
    doc.setDocumentMargin(0)
    doc.setPageSize(page)
    # screenshots at about 290 dpi in the text column: sharp, but not oversized
    for name in sorted(os.listdir(shots)):
        if name.endswith(".png"):
            img = QtGui.QImage(os.path.join(shots, name))
            if img.width() > 2000:
                img = img.scaledToWidth(2000, QtCore.Qt.SmoothTransformation)
            doc.addResource(QtGui.QTextDocument.ImageResource, QtCore.QUrl(f"shot:{name}"), img)
    doc.setHtml(content(shots))
    scale = writer.resolution() / 72.0
    painter = QtGui.QPainter(writer)
    painter.scale(scale, scale)
    font = QtGui.QFont("Helvetica")
    font.setPixelSize(8)                  # the painter works in points already
    for i in range(doc.pageCount()):
        if i:
            writer.newPage()
        painter.save()
        painter.translate(0, -i * page.height())
        doc.drawContents(painter, QtCore.QRectF(0, i * page.height(), page.width(), page.height()))
        painter.restore()
        if i:
            painter.setFont(font)
            painter.setPen(QtGui.QColor("#777777"))
            painter.drawText(QtCore.QRectF(0, page.height() + 6, page.width(), footer - 6),
                             QtCore.Qt.AlignLeft, f"GNSS-Lab {__version__} – User manual")
            painter.drawText(QtCore.QRectF(0, page.height() + 6, page.width(), footer - 6),
                             QtCore.Qt.AlignRight, str(i + 1))
    painter.end()
    print(f"written: {out} ({doc.pageCount()} pages)")


if __name__ == "__main__":
    build(os.path.abspath(sys.argv[1]),
          sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, "docs", "GNSS-Lab-Manual.pdf"))
