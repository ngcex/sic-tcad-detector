# Device file and user doping profile in the app

**Why.** Bring a user's own device into the simulator without writing Python.

**What.** (1) Save the sidebar device to a file. (2) Load it back; every page uses it.
(3) "Use in simulator" on the C-V inversion and SIMS results. (4) Upload a doping profile
(the existing `etna.donor_table/1` JSON), replacing only the doping fields.

**Non-goals.** Other semiconductors, new physics, lifetimes (next step), raw CSV profile
upload in the sidebar (SIMS depth is from the surface: the Measurements tab handles it).

**Approaches for a loaded device.** Locked (chosen): the sidebar shows a summary and
"Remove"; what is shown is what is computed. Editable (rejected): prefill the widgets;
much more work and several fields have no widget.

**Guarantees.** Nothing loaded = same numbers as before. A bad file stops the run with a
message, never a silent fallback. With a user device or profile the app says dark current
is not calibrated.
