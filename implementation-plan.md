# VIAMD OpenXR implementation plan

## Goal and scope

Add optional 6DoF OpenXR support for Quest 3 on Ubuntu using WiVRn, while
preserving the existing desktop experience. Start with a stereo molecular
view and desktop mirror; add controller interaction and spatial UI afterward.

The initial target is X11/GLX. Native Wayland/EGL, standalone Quest rendering,
and multiview optimizations are outside the first milestone.

## Current status

The optional OpenXR build, stereo scene, and letterboxed desktop mirror are
implemented experimentally. Desktop and OpenXR builds and camera tests pass;
a simulated Monado headset submitted distinct stereo images with OpenXR
validation enabled. Runtime-loss fallback was also tested with the simulator.
Simulated stereo images were checked for a protein cartoon, a small molecule,
and a coarse-grained membrane. The `nucleotides.gro` test fixture rendered
blank in both the desktop render and headset during the VR session, so it
remains unresolved.

Controller action bindings and pose sampling are in place. Input is cleared on
focus loss or inactive actions, and pose validity and tracking are exposed
separately. Grips move, rotate and scale the molecular view; the right trigger
selects opaque representations, the right thumbstick steps through frames,
and right A resets the view. Simulated input has exercised these controls;
Quest controller behavior remains unverified. An experimental world-locked
composition layer displays a copy of the desktop window; left X toggles it,
left Y recenters it, and the right controller can point and click. This has
only been tested with simulated input. Native file dialogs and text entry
still require the desktop.

Milestone one is not yet accepted: Quest/WiVRn hardware, tracking, color,
comfort, performance, and representative complex scenes still need testing.
Quest validation, a dedicated spatial UI, and the USB helper remain future work.
Experimental, session-only VR switches allow testing TAA, post-process depth
of field and per-eye ray-traced lighting. They default off and have been
exercised with a simulated headset, not Quest hardware.

## 1. Establish the development environment

- Install the OpenXR loader and development headers and ADB using the
  appropriate Ubuntu packages. Install WiVRn using its documented Ubuntu
  package or Flatpak and install a protocol-compatible client on the headset.
- Start the WiVRn server, authorize the headset for ADB, and verify a wired
  connection with WiVRn's documented `adb reverse tcp:9757 tcp:9757` procedure.
  The Android package name depends on how the client was installed; do not
  hard-code it without verification.
- Verify that a separate OpenXR application works on the connected headset
  before debugging VIAMD. Check the runtime selected by the loader in the
  application environment. WiVRn may configure the active runtime when a
  headset connects and restore it afterward; do not overwrite the user's
  runtime configuration.
- Once the procedure is verified, add a small USB connection helper under
  `tools/`, with clear diagnostics for missing ADB, an unauthorized or
  ambiguous device, and a missing client. Do not install packages or change
  system configuration from the helper.

## 2. Optional build and runtime entry

- Add `VIAMD_ENABLE_OPENXR`, default **OFF**. Only find and link the OpenXR
  loader and compile XR-specific sources when enabled. A missing dependency
  must not affect ordinary builds; an explicitly enabled build must explain
  missing prerequisites.
- Retain the existing GLFW OpenGL window and context. Use the existing X11/GLX
  backend first; verify the runtime's graphics requirements and use the native
  display, GLX context, drawable and compatible FBConfig for the session.
  Check extension availability and supported OpenGL versions before creating
  the session.
- Add `--vr` without breaking file arguments or default dataset loading:
  argument handling currently treats valid arguments as file paths.
  Without `--vr`, preserve desktop behavior. If XR initialization or a
  running session fails, report the reason and return to desktop mode.
- Keep XR ownership in a small `src/vr/` module with explicit initialization,
  frame, and shutdown interfaces. Destroy XR resources before destroying the
  GLFW OpenGL context.

## 3. Milestone one: stereo scene and desktop mirror

### Rendering architecture

- Refactor the current main-view pipeline in `src/main.cpp` so that scene
  updates and GPU uploads occur once per application frame, while rendering
  accepts explicit view/projection matrices, dimensions, and output target.
  Do not repeat frame ticks, simulation/trajectory updates, or component
  updates for the second eye.
- Separate per-eye view parameters, render targets, and temporal history.
  `ViewParam` currently stores current/previous matrices, while rendering also
  shares the G-buffer, post-processing, lazy-render and ray-tracing state.
  Audit these paths rather than simply calling `render_scene` twice. Disable
  effects that cannot yet maintain correct independent eye histories, with an
  explicit VR-mode indication; preserve the desktop settings.
- Convert each OpenXR eye pose and asymmetric field of view to VIAMD's matrix
  conventions. Define the molecule-to-room transform and units explicitly:
  OpenXR poses are in meters, while molecular coordinates and clip distances
  must be converted consistently. Start with a comfortable, adjustable scale
  and near plane, and check hand/head movement and depth perception on-device.
- Keep desktop UI and input functional in this milestone. Mirror one rendered
  eye inside the desktop viewport, preserving the existing desktop UI.

### OpenXR lifecycle and frame loop

- Create the instance, system, session, and a supported reference space;
  prefer stage when available and fall back to local. Handle reference-space
  changes and invalid/untracked view poses without using stale transforms.
- Poll events and implement session transitions, including READY/begin,
  STOPPING/end, loss, and exit. Continue pumping desktop events throughout.
- Enumerate supported swapchain formats and view configurations; use the
  runtime's recommended sizes and a supported sample count. Prefer an sRGB
  color format only when supported and compatible with the output pipeline.
  Use application-owned depth attachments initially; submit a depth layer
  later only if the extension and depth semantics are verified.
- For each running frame, pair `xrWaitFrame`, `xrBeginFrame`, and `xrEndFrame`.
  Respect `shouldRender`; submit no projection layer when rendering is skipped
  or views are invalid. Locate both eyes at the predicted display time, then
  acquire, wait for, render to, and release each image before submission.
  Handle errors and partially initialized resources explicitly.
- Copy or blit the mirror while the eye image is still acquired, or mirror
  from an application-owned texture. Never access a released swapchain image.
  Verify orientation, cropping and color conversion rather than assuming a
  direct blit is correct. Avoid desktop vsync blocking XR frame pacing while
  retaining desktop responsiveness.

### Milestone one acceptance

- Desktop-only builds and launches work without OpenXR installed or a headset
  connected. Existing file arguments and desktop UI still work.
- With WiVRn connected, `--vr` displays a loaded molecule in both eyes with
  correct stereo, head translation and rotation; the desktop mirrors an eye.
- Missing runtime, disconnected headset, skipped frames, and session loss are
  reported and leave a usable desktop application without crashes or leaks.
- Verify atoms, bonds, secondary structures, transparent surfaces and volumes
  with representative datasets. Document any temporarily disabled VR effects.

## 4. Controllers and spatial UI

- Add an action set with suggested Quest Touch bindings and pose spaces. Sync
  actions once per XR frame and handle inactive actions, focus changes,
  tracking loss and controller disconnects. Haptics are optional.
- Implement one-hand molecule translation/rotation, two-hand scale and pivot,
  trigger selection, timeline scrubbing, UI toggle/recenter and view reset.
  Keep the molecule transform separate from molecular coordinates so
  measurements and saved data retain their original units.
- The initial quad layer copies the desktop window; a dedicated offscreen
  Dear ImGui panel remains future work.
  Negotiate supported formats and layer limits; validate alpha, color space,
  size and compositor behavior on WiVRn instead of assuming hardware
  reprojection or text quality. Keep desktop UI usable.
- Raycast the active controller aim pose against the quad and route pointer and
  trigger events to ImGui. Define input ownership so a UI click cannot also
  select an atom, and release held buttons on focus or tracking loss.
- Validate the interaction mapping, comfortable panel placement, scaling,
  picking and timeline behavior on the headset before declaring it complete.

## 5. Verification and performance

- Add focused automated tests for pose/projection conversion, coordinate
  scaling, asymmetric frustums, per-eye history isolation, session transitions,
  and controller/quad intersection. Test lifecycle and error paths with a
  mock or test runtime where practical; hardware-only checks remain manual.
- Build and test both OpenXR-disabled and OpenXR-enabled configurations.
  Check desktop rendering, file loading, UI, screenshots, and representative
  scenes for regressions. Record exact runtime, driver, GPU, headset refresh
  rate, resolution and dataset for headset tests.
- Measure combined stereo GPU time and missed frames with representative
  trajectories. At 90 Hz the frame period is 11.1 ms; at 120 Hz it is
  8.3 ms. These are total frame budgets, not a guarantee that the application
  can use the entire period: compositor, encoding and scheduling need time.
  Profile first; consider render-scale adjustment or multiview only after
  establishing correctness and checking runtime/driver support.
- Check linear/sRGB output, left/right consistency, clipping, near-field
  comfort, reconnects, and teardown. No milestone is complete until its
  acceptance checks have been recorded.

## References

- [WiVRn installation, runtime behavior and wired connection](https://github.com/WiVRn/WiVRn#readme)
- [OpenXR specification](https://registry.khronos.org/OpenXR/specs/1.1/html/xrspec.html)
