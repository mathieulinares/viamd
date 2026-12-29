#if VIAMD_ENABLE_OPENXR

#include "utest.h"
#include <vr/xr_input.h>

#include <cstring>

namespace {

template<typename T>
T handle(uintptr_t value) {
    return reinterpret_cast<T>(value);
}

struct FakeRuntime {
    uintptr_t next_handle = 10;
    uint64_t next_path = 1;
    XrResult sync_result = XR_SUCCESS;
    bool fail_float = false;
    bool pose_active = true;
    bool value_active = true;
    int fail_space_after = -1;
    unsigned spaces_created = 0;
    unsigned suggestions = 0;
    XrPath x_path = XR_NULL_PATH, y_path = XR_NULL_PATH;
    XrAction x_action = XR_NULL_HANDLE, y_action = XR_NULL_HANDLE;
    unsigned attached = 0;
    unsigned spaces_destroyed = 0;
    unsigned sets_destroyed = 0;
} runtime;

}

extern "C" {

XRAPI_ATTR XrResult XRAPI_CALL xrResultToString(XrInstance, XrResult, char buffer[XR_MAX_RESULT_STRING_SIZE]) {
    std::strcpy(buffer, "test error");
    return XR_SUCCESS;
}

XRAPI_ATTR XrResult XRAPI_CALL xrStringToPath(XrInstance, const char* text, XrPath* path) {
    *path = runtime.next_path++;
    if (!std::strcmp(text, "/user/hand/left/input/x/click")) runtime.x_path = *path;
    if (!std::strcmp(text, "/user/hand/left/input/y/click")) runtime.y_path = *path;
    return XR_SUCCESS;
}

XRAPI_ATTR XrResult XRAPI_CALL xrCreateActionSet(XrInstance, const XrActionSetCreateInfo*, XrActionSet* set) {
    *set = handle<XrActionSet>(runtime.next_handle++);
    return XR_SUCCESS;
}

XRAPI_ATTR XrResult XRAPI_CALL xrCreateAction(XrActionSet, const XrActionCreateInfo*, XrAction* action) {
    *action = handle<XrAction>(runtime.next_handle++);
    return XR_SUCCESS;
}

XRAPI_ATTR XrResult XRAPI_CALL xrSuggestInteractionProfileBindings(XrInstance, const XrInteractionProfileSuggestedBinding* info) {
    ++runtime.suggestions;
    for (uint32_t i = 0; i < info->countSuggestedBindings; ++i) {
        const XrActionSuggestedBinding& binding = info->suggestedBindings[i];
        if (binding.binding == runtime.x_path) runtime.x_action = binding.action;
        if (binding.binding == runtime.y_path) runtime.y_action = binding.action;
    }
    return XR_SUCCESS;
}

XRAPI_ATTR XrResult XRAPI_CALL xrAttachSessionActionSets(XrSession, const XrSessionActionSetsAttachInfo*) {
    ++runtime.attached;
    return XR_SUCCESS;
}

XRAPI_ATTR XrResult XRAPI_CALL xrCreateActionSpace(XrSession, const XrActionSpaceCreateInfo*, XrSpace* space) {
    if (runtime.fail_space_after >= 0 && runtime.spaces_created == (unsigned)runtime.fail_space_after) {
        return XR_ERROR_RUNTIME_FAILURE;
    }
    *space = handle<XrSpace>(runtime.next_handle++);
    ++runtime.spaces_created;
    return XR_SUCCESS;
}

XRAPI_ATTR XrResult XRAPI_CALL xrSyncActions(XrSession, const XrActionsSyncInfo*) {
    return runtime.sync_result;
}

XRAPI_ATTR XrResult XRAPI_CALL xrGetActionStatePose(XrSession, const XrActionStateGetInfo* info, XrActionStatePose* state) {
    state->isActive = runtime.pose_active && info->subactionPath == 1;
    return XR_SUCCESS;
}

XRAPI_ATTR XrResult XRAPI_CALL xrLocateSpace(XrSpace, XrSpace, XrTime, XrSpaceLocation* location) {
    location->locationFlags = XR_SPACE_LOCATION_POSITION_VALID_BIT | XR_SPACE_LOCATION_ORIENTATION_VALID_BIT |
                              XR_SPACE_LOCATION_ORIENTATION_TRACKED_BIT;
    location->pose.position.x = 2.0f;
    location->pose.orientation.w = 1.0f;
    return XR_SUCCESS;
}

XRAPI_ATTR XrResult XRAPI_CALL xrGetActionStateFloat(XrSession, const XrActionStateGetInfo*, XrActionStateFloat* state) {
    if (runtime.fail_float) return XR_ERROR_RUNTIME_FAILURE;
    state->isActive = runtime.value_active;
    state->currentState = 0.75f;
    return XR_SUCCESS;
}

XRAPI_ATTR XrResult XRAPI_CALL xrGetActionStateVector2f(XrSession, const XrActionStateGetInfo*, XrActionStateVector2f* state) {
    state->isActive = runtime.value_active;
    state->currentState = {0.25f, -0.5f};
    return XR_SUCCESS;
}

XRAPI_ATTR XrResult XRAPI_CALL xrGetActionStateBoolean(XrSession, const XrActionStateGetInfo*, XrActionStateBoolean* state) {
    state->isActive = runtime.value_active;
    state->currentState = XR_TRUE;
    state->changedSinceLastSync = XR_TRUE;
    return XR_SUCCESS;
}

XRAPI_ATTR XrResult XRAPI_CALL xrDestroySpace(XrSpace) {
    ++runtime.spaces_destroyed;
    return XR_SUCCESS;
}

XRAPI_ATTR XrResult XRAPI_CALL xrDestroyActionSet(XrActionSet) {
    ++runtime.sets_destroyed;
    return XR_SUCCESS;
}

}

UTEST(viamd_xr_input, updates_and_clears_controller_state) {
    runtime = {};
    vr::Input input = {};
    ASSERT_TRUE(vr::input_initialize(&input, handle<XrInstance>(1), handle<XrSession>(2)));
    EXPECT_EQ(2U, runtime.suggestions);
    EXPECT_EQ(input.toggle_ui, runtime.x_action);
    EXPECT_EQ(input.recenter_ui, runtime.y_action);
    EXPECT_NE(input.toggle_ui, input.recenter_ui);
    EXPECT_EQ(1U, runtime.attached);
    ASSERT_TRUE(vr::input_sync(&input, handle<XrSpace>(3), 123));
    EXPECT_TRUE(input.hands_state[0].aim.active);
    EXPECT_TRUE(input.hands_state[0].aim.position_valid);
    EXPECT_FALSE(input.hands_state[0].aim.position_tracked);
    EXPECT_TRUE(input.hands_state[0].aim.orientation_tracked);
    EXPECT_NEAR(2.0f, input.hands_state[0].aim.pose.position.x, 0.0001f);
    EXPECT_FALSE(input.hands_state[1].aim.active);
    EXPECT_NEAR(0.75f, input.hands_state[0].trigger.value, 0.0001f);
    EXPECT_NEAR(-0.5f, input.hands_state[0].thumbstick.y, 0.0001f);
    EXPECT_TRUE(input.hands_state[0].toggle_ui.pressed);
    EXPECT_TRUE(input.hands_state[0].toggle_ui.changed);
    EXPECT_TRUE(input.hands_state[0].recenter_ui.pressed);

    runtime.pose_active = false;
    runtime.value_active = false;
    ASSERT_TRUE(vr::input_sync(&input, handle<XrSpace>(3), 124));
    EXPECT_FALSE(input.hands_state[0].aim.active);
    EXPECT_FALSE(input.hands_state[0].aim.position_valid);
    EXPECT_FALSE(input.hands_state[0].toggle_ui.pressed);
    EXPECT_FALSE(input.hands_state[0].recenter_ui.pressed);
    EXPECT_NEAR(0.0f, input.hands_state[0].trigger.value, 0.0001f);

    runtime.pose_active = true;
    runtime.value_active = true;
    ASSERT_TRUE(vr::input_sync(&input, handle<XrSpace>(3), 125));
    runtime.sync_result = XR_SESSION_NOT_FOCUSED;
    ASSERT_TRUE(vr::input_sync(&input, handle<XrSpace>(3), 126));
    EXPECT_FALSE(input.hands_state[0].aim.active);
    EXPECT_FALSE(input.hands_state[0].toggle_ui.pressed);

    runtime.sync_result = XR_SUCCESS;
    ASSERT_TRUE(vr::input_sync(&input, handle<XrSpace>(3), 127));
    runtime.fail_float = true;
    EXPECT_FALSE(vr::input_sync(&input, handle<XrSpace>(3), 128));
    EXPECT_FALSE(input.hands_state[0].aim.active);
    EXPECT_FALSE(input.hands_state[0].toggle_ui.pressed);

    vr::input_destroy_spaces(&input);
    vr::input_destroy_actions(&input);
    EXPECT_EQ(4U, runtime.spaces_destroyed);
    EXPECT_EQ(1U, runtime.sets_destroyed);
}

UTEST(viamd_xr_input, cleans_up_partial_initialization) {
    runtime = {};
    runtime.fail_space_after = 2;
    vr::Input input = {};
    EXPECT_FALSE(vr::input_initialize(&input, handle<XrInstance>(1), handle<XrSession>(2)));
    vr::input_destroy_spaces(&input);
    vr::input_destroy_actions(&input);
    EXPECT_EQ(2U, runtime.spaces_destroyed);
    EXPECT_EQ(1U, runtime.sets_destroyed);
}

#endif
