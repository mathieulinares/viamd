#include "xr_input.h"

#include <core/md_log.h>
#include <cstring>

namespace vr {
namespace {

bool check(Input* input, XrResult result, const char* operation) {
    if (XR_SUCCEEDED(result)) return true;
    char name[XR_MAX_RESULT_STRING_SIZE] = {};
    xrResultToString(input->instance, result, name);
    MD_LOG_ERROR("OpenXR input: %s failed: %s (%d)", operation, name[0] ? name : "unknown error", (int)result);
    return false;
}

bool path(Input* input, const char* text, XrPath* out) {
    return check(input, xrStringToPath(input->instance, text, out), "xrStringToPath");
}

bool action(Input* input, XrAction* out, XrActionType type, const char* name, const char* label) {
    XrActionCreateInfo info{XR_TYPE_ACTION_CREATE_INFO};
    info.actionType = type;
    std::strncpy(info.actionName, name, sizeof(info.actionName) - 1);
    std::strncpy(info.localizedActionName, label, sizeof(info.localizedActionName) - 1);
    info.countSubactionPaths = 2;
    info.subactionPaths = input->hands;
    return check(input, xrCreateAction(input->action_set, &info, out), "xrCreateAction");
}

template<size_t N>
bool suggest(Input* input, const char* profile, const XrAction (&actions)[N], const char* const (&paths)[N]) {
    XrPath profile_path;
    if (!path(input, profile, &profile_path)) return false;
    XrActionSuggestedBinding bindings[N] = {};
    for (size_t i = 0; i < N; ++i) {
        bindings[i].action = actions[i];
        if (!path(input, paths[i], &bindings[i].binding)) return false;
    }
    XrInteractionProfileSuggestedBinding info{XR_TYPE_INTERACTION_PROFILE_SUGGESTED_BINDING};
    info.interactionProfile = profile_path;
    info.countSuggestedBindings = (uint32_t)N;
    info.suggestedBindings = bindings;
    return check(input, xrSuggestInteractionProfileBindings(input->instance, &info), "xrSuggestInteractionProfileBindings");
}

bool space(Input* input, XrAction action_handle, XrPath hand, XrSpace* out) {
    XrActionSpaceCreateInfo info{XR_TYPE_ACTION_SPACE_CREATE_INFO};
    info.action = action_handle;
    info.subactionPath = hand;
    info.poseInActionSpace.orientation.w = 1.0f;
    return check(input, xrCreateActionSpace(input->session, &info, out), "xrCreateActionSpace");
}

bool pose_state(Input* input, XrAction action_handle, XrPath hand, XrSpace space_handle,
                XrSpace reference_space, XrTime time, ControllerPose* out) {
    XrActionStateGetInfo info{XR_TYPE_ACTION_STATE_GET_INFO};
    info.action = action_handle;
    info.subactionPath = hand;
    XrActionStatePose state{XR_TYPE_ACTION_STATE_POSE};
    if (!check(input, xrGetActionStatePose(input->session, &info, &state), "xrGetActionStatePose")) return false;
    out->active = state.isActive;
    if (out->active) {
        XrSpaceLocation location{XR_TYPE_SPACE_LOCATION};
        if (!check(input, xrLocateSpace(space_handle, reference_space, time, &location), "xrLocateSpace")) return false;
        out->position_valid = (location.locationFlags & XR_SPACE_LOCATION_POSITION_VALID_BIT) != 0;
        out->orientation_valid = (location.locationFlags & XR_SPACE_LOCATION_ORIENTATION_VALID_BIT) != 0;
        out->position_tracked = (location.locationFlags & XR_SPACE_LOCATION_POSITION_TRACKED_BIT) != 0;
        out->orientation_tracked = (location.locationFlags & XR_SPACE_LOCATION_ORIENTATION_TRACKED_BIT) != 0;
        out->pose = location.pose;
    }
    return true;
}

bool float_state(Input* input, XrAction action_handle, XrPath hand, ControllerFloat* out) {
    XrActionStateGetInfo info{XR_TYPE_ACTION_STATE_GET_INFO};
    info.action = action_handle;
    info.subactionPath = hand;
    XrActionStateFloat state{XR_TYPE_ACTION_STATE_FLOAT};
    if (!check(input, xrGetActionStateFloat(input->session, &info, &state), "xrGetActionStateFloat")) return false;
    out->active = state.isActive;
    if (out->active) out->value = state.currentState;
    return true;
}

bool button_state(Input* input, XrAction action_handle, XrPath hand, ControllerButton* out) {
    XrActionStateGetInfo info{XR_TYPE_ACTION_STATE_GET_INFO};
    info.action = action_handle;
    info.subactionPath = hand;
    XrActionStateBoolean state{XR_TYPE_ACTION_STATE_BOOLEAN};
    if (!check(input, xrGetActionStateBoolean(input->session, &info, &state), "xrGetActionStateBoolean")) return false;
    out->active = state.isActive;
    if (out->active) {
        out->pressed = state.currentState;
        out->changed = state.changedSinceLastSync;
    }
    return true;
}

bool stick_state(Input* input, XrPath hand, ControllerStick* out) {
    XrActionStateGetInfo info{XR_TYPE_ACTION_STATE_GET_INFO};
    info.action = input->thumbstick;
    info.subactionPath = hand;
    XrActionStateVector2f state{XR_TYPE_ACTION_STATE_VECTOR2F};
    if (!check(input, xrGetActionStateVector2f(input->session, &info, &state), "xrGetActionStateVector2f")) return false;
    out->active = state.isActive;
    if (out->active) {
        out->x = state.currentState.x;
        out->y = state.currentState.y;
    }
    return true;
}

}

bool input_initialize(Input* input, XrInstance instance, XrSession session) {
    input->instance = instance;
    input->session = session;
    if (!path(input, "/user/hand/left", &input->hands[0]) ||
        !path(input, "/user/hand/right", &input->hands[1])) return false;
    XrActionSetCreateInfo set_info{XR_TYPE_ACTION_SET_CREATE_INFO};
    std::strcpy(set_info.actionSetName, "viamd");
    std::strcpy(set_info.localizedActionSetName, "VIAMD");
    if (!check(input, xrCreateActionSet(instance, &set_info, &input->action_set), "xrCreateActionSet") ||
        !action(input, &input->aim, XR_ACTION_TYPE_POSE_INPUT, "aim", "Aim pose") ||
        !action(input, &input->grip, XR_ACTION_TYPE_POSE_INPUT, "grip", "Grip pose") ||
        !action(input, &input->trigger, XR_ACTION_TYPE_FLOAT_INPUT, "trigger", "Trigger") ||
        !action(input, &input->squeeze, XR_ACTION_TYPE_FLOAT_INPUT, "squeeze", "Squeeze") ||
        !action(input, &input->thumbstick, XR_ACTION_TYPE_VECTOR2F_INPUT, "thumbstick", "Thumbstick") ||
        !action(input, &input->toggle_ui, XR_ACTION_TYPE_BOOLEAN_INPUT, "toggle_ui", "Toggle UI") ||
        !action(input, &input->recenter_ui, XR_ACTION_TYPE_BOOLEAN_INPUT, "recenter_ui", "Recenter UI") ||
        !action(input, &input->reset_view, XR_ACTION_TYPE_BOOLEAN_INPUT, "reset_view", "Reset view")) return false;

    const XrAction touch_actions[] = {
        input->aim, input->aim, input->grip, input->grip, input->trigger, input->trigger,
        input->squeeze, input->squeeze, input->thumbstick, input->thumbstick,
        input->toggle_ui, input->recenter_ui, input->reset_view,
    };
    const char* touch_paths[] = {
        "/user/hand/left/input/aim/pose", "/user/hand/right/input/aim/pose",
        "/user/hand/left/input/grip/pose", "/user/hand/right/input/grip/pose",
        "/user/hand/left/input/trigger/value", "/user/hand/right/input/trigger/value",
        "/user/hand/left/input/squeeze/value", "/user/hand/right/input/squeeze/value",
        "/user/hand/left/input/thumbstick", "/user/hand/right/input/thumbstick",
        "/user/hand/left/input/x/click", "/user/hand/left/input/y/click",
        "/user/hand/right/input/a/click",
    };
    const XrAction simple_actions[] = {input->aim, input->aim, input->grip, input->grip};
    const char* simple_paths[] = {
        "/user/hand/left/input/aim/pose", "/user/hand/right/input/aim/pose",
        "/user/hand/left/input/grip/pose", "/user/hand/right/input/grip/pose",
    };
    if (!suggest(input, "/interaction_profiles/oculus/touch_controller", touch_actions, touch_paths) ||
        !suggest(input, "/interaction_profiles/khr/simple_controller", simple_actions, simple_paths)) return false;

    XrSessionActionSetsAttachInfo attach{XR_TYPE_SESSION_ACTION_SETS_ATTACH_INFO};
    attach.countActionSets = 1;
    attach.actionSets = &input->action_set;
    if (!check(input, xrAttachSessionActionSets(session, &attach), "xrAttachSessionActionSets")) return false;
    for (unsigned i = 0; i < 2; ++i) {
        if (!space(input, input->aim, input->hands[i], &input->aim_spaces[i]) ||
            !space(input, input->grip, input->hands[i], &input->grip_spaces[i])) return false;
    }
    return true;
}

bool input_sync(Input* input, XrSpace reference_space, XrTime predicted_time) {
    input_clear(input);
    XrActiveActionSet active{input->action_set, XR_NULL_PATH};
    XrActionsSyncInfo sync{XR_TYPE_ACTIONS_SYNC_INFO};
    sync.countActiveActionSets = 1;
    sync.activeActionSets = &active;
    const XrResult result = xrSyncActions(input->session, &sync);
    if (result == XR_SESSION_NOT_FOCUSED) return true;
    if (!check(input, result, "xrSyncActions")) return false;
    ControllerState states[2] = {};
    for (unsigned i = 0; i < 2; ++i) {
        const XrPath hand = input->hands[i];
        ControllerState& state = states[i];
        if (!pose_state(input, input->aim, hand, input->aim_spaces[i], reference_space, predicted_time, &state.aim) ||
            !pose_state(input, input->grip, hand, input->grip_spaces[i], reference_space, predicted_time, &state.grip) ||
            !float_state(input, input->trigger, hand, &state.trigger) ||
            !float_state(input, input->squeeze, hand, &state.squeeze) ||
            !stick_state(input, hand, &state.thumbstick) ||
            !button_state(input, input->toggle_ui, hand, &state.toggle_ui) ||
            !button_state(input, input->recenter_ui, hand, &state.recenter_ui) ||
            !button_state(input, input->reset_view, hand, &state.reset_view)) return false;
    }
    input->hands_state[0] = states[0];
    input->hands_state[1] = states[1];
    return true;
}

void input_clear(Input* input) {
    input->hands_state[0] = {};
    input->hands_state[1] = {};
}

void input_destroy_spaces(Input* input) {
    for (unsigned i = 0; i < 2; ++i) {
        if (input->aim_spaces[i]) check(input, xrDestroySpace(input->aim_spaces[i]), "xrDestroySpace");
        if (input->grip_spaces[i]) check(input, xrDestroySpace(input->grip_spaces[i]), "xrDestroySpace");
        input->aim_spaces[i] = input->grip_spaces[i] = XR_NULL_HANDLE;
    }
    input_clear(input);
}

void input_destroy_actions(Input* input) {
    if (input->action_set) check(input, xrDestroyActionSet(input->action_set), "xrDestroyActionSet");
    *input = {};
}

}
