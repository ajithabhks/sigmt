# EDI Merger user guide

Use the EDI Merger to combine magnetotelluric responses from several EDI files for the same
station. For example, you can combine frequency bands from two processing runs
and resolve overlapping estimates before saving a broadband response.

## Open the merger and load files

1. In the SigMT Metronix or Phoenix window, click **Open EDI merger**.
2. Choose **File → Select EDI Files…** and select the files you want to merge.
3. The sounding curves appear in the main window. **Show Loaded EDI Files** lists the files in the
   current selection. If filenames repeat, the merger displays numbered names such as
   `run_2.edi`.

Selecting another batch of files replaces the current selection and clears its edits.

## Inspect the sounding curves

Use the **Sounding curve components** dropdown to switch views.

| View | Square marker | Circle marker | Top panel | Bottom panel |
| --- | --- | --- | --- | --- |
| **Zxy–Zyx** | Zxy | Zyx | Apparent resistivity | Phase |
| **Zxx–Zyy** | Zxx | Zyy | Apparent resistivity | Phase |
| **Tzx–Tzy** | Tzx | Tzy | Real Tipper | Imaginary Tipper |

The legend above the panels updates when you switch views. Marker shapes identify components,
and each source file keeps the same color across views.

Frequency decreases from left to right. Missing values leave gaps. An EDI without tipper data
still contributes its available impedance points.
The Zyx plot uses the phase of `−Zyx` for display. Export uses the original impedance values.

Use the plot toolbar to pan and zoom. Click **Reset Axis** to fit the visible points in the
selected view.

## Exclude and restore points

1. Click **Start Editing**.
2. Left-click a point to exclude the pair at that frequency for that source file. To exclude
   only the clicked component, check **Edit individual components** before clicking. An
   exclusion applies to both panels of the selected view.
3. Click **Undo** or right-click the plot to restore the latest exclusion in the selected view.
   **Reset All Edits** restores every exclusion in that view and clears its undo history.
4. Click **End Editing** to return to viewing mode. Your exclusions remain in effect.

Turn off toolbar pan or zoom before editing points. Changes in one view leave the other
component pairs available for independent editing.

## Review duplicate frequencies

The button beside **Reset Axis** shows **Duplicates exist** in red or **No duplicates** in
green for the selected view. A duplicate is more than one retained estimate of the same
component at exactly the same frequency. Click the button to see the frequencies, components,
and estimate counts.

For example, if two files contribute Zxy at 100 Hz, enable **Edit individual components** and
exclude the unwanted Zxy point. The Zyx estimate from that source can still be retained.

## Export the merged EDI

1. Choose **File → Export EDI File…**. Export checks all three component pairs for duplicates.
2. If duplicates remain, choose **Cancel** to review them or **Export Anyway** to keep the first
   retained estimate in file load order for each affected frequency and component.
3. Choose a filename and save. The merger writes one row per frequency in descending order.
   Different retained components at the same frequency can come from different source files.

The output includes retained impedance, tipper, and associated variances. Check **Include
coherency** in the save dialog to add Ex and Ey coherency where it can be assigned to the retained
impedance source row. The checkbox starts unchecked and remembers your last confirmed choice
while the EDI Merger is open.

**Save plots as PNG** saves images of the exported responses beside the EDI file.
Available views produce files ending in `_zxy_zyx.png`, `_zxx_zyy.png`, and `_tipper.png`.
The legend above each plot identifies the components. The first component is red and the second
is blue, as in the main SigMT plots. The tipper image shows real parts above imaginary parts.
The checkbox starts checked. Uncheck it to save only the EDI file. The dialog remembers your
last confirmed choice while the EDI Merger is open.

Missing values use the EDI header's `EMPTY` marker. The merger uses the first input header with
five `HMEAS` records, or the last loaded input header if none has five.

Use input EDIs whose responses already share the same coordinate orientation. The merger
exports the response values without rotation metadata.
