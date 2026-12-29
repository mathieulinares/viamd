#pragma once

#include <openxr/openxr.h>

namespace vr {

struct ControllerPose {
    bool active = false;
    bool position_valid = false;
    bool orientation_valid = false;
    bool position_tracked = false;
    bool orientation_tracked = false;
    XrPosef pose = {}; // Current XR reference space, in meters; validity is given by the flags above.
};

struct ControllerFloat {
    bool active = false;
    float value = 0.0f;
};

struct ControllerButton {
    bool active = false;
    bool pressed = false;
    bool changed = false;
};

struct ControllerStick {
    bool active = false;
    float x = 0.0f;
    float y = 0.0f;
};

struct ControllerState {
    ControllerPose aim;
    ControllerPose grip;
    ControllerFloat trigger;
    ControllerFloat squeeze;
    ControllerStick thumbstick;
    ControllerButton toggle_ui;
    ControllerButton recenter_ui;
    ControllerButton reset_view;
};

struct Input {
    XrInstance instance = XR_NULL_HANDLE;
    XrSession session = XR_NULL_HANDLE;
    XrActionSet action_set = XR_NULL_HANDLE;
    XrPath hands[2] = {};
    XrAction aim = XR_NULL_HANDLE;
    XrAction grip = XR_NULL_HANDLE;
    XrAction trigger = XR_NULL_HANDLE;
    XrAction squeeze = XR_NULL_HANDLE;
    XrAction thumbstick = XR_NULL_HANDLE;
    XrAction toggle_ui = XR_NULL_HANDLE;
    XrAction recenter_ui = XR_NULL_HANDLE;
    XrAction reset_view = XR_NULL_HANDLE;
    XrSpace aim_spaces[2] = {};
    XrSpace grip_spaces[2] = {};
    ControllerState hands_state[2] = {};
};

bool input_initialize(Input* input, XrInstance instance, XrSession session);
bool input_sync(Input* input, XrSpace reference_space, XrTime predicted_time);
void input_clear(Input* input);
void input_destroy_spaces(Input* input);
void input_destroy_actions(Input* input);

}
