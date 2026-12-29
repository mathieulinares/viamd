#pragma once

#include "xr_math.h"

namespace vr {

struct GrabHand {
    bool tracked = false;
    float squeeze = 0.0f;
    Pose pose = {};
};

struct GrabState {
    md_float4x4_t transform = MD_MAT4_IDENT_INIT;
    md_float4x4_t anchor_transform = MD_MAT4_IDENT_INIT;
    Pose anchor_hand = {};
    md_float3_t anchor_center = {};
    md_float3_t anchor_axis = {};
    float anchor_distance = 0.0f;
    float scale = 1.0f;
    float anchor_scale = 1.0f;
    bool held[2] = {};
    int mode = 0;
};

struct TriggerState {
    bool armed = false;
    bool pressed = false;
};

static inline bool trigger_update(TriggerState* state, bool active, float value) {
    if (!active) {
        *state = {};
    } else if (value <= 0.4f) {
        state->armed = true;
        state->pressed = false;
    } else if (value >= 0.7f && state->armed && !state->pressed) {
        state->pressed = true;
        return true;
    }
    return false;
}

struct ScrubState {
    int direction = 0;
    float elapsed = 0.0f;
};

static inline int scrub_update(ScrubState* state, bool active, float x, float delta_seconds) {
    const int direction = active && x > 0.6f ? 1 : (active && x < -0.6f ? -1 : 0);
    if (direction != state->direction) {
        state->direction = direction;
        state->elapsed = 0.0f;
        return direction;
    }
    int steps = 0;
    if (direction) {
        state->elapsed += MD_CLAMP(delta_seconds, 0.0f, 0.1f);
        while (state->elapsed >= 0.125f) {
            state->elapsed -= 0.125f;
            steps += direction;
        }
    }
    return steps;
}

static inline md_quat_t rotation_between(md_float3_t from, md_float3_t to) {
    from = md_float3_normalize(from);
    to = md_float3_normalize(to);
    const float dot = MD_CLAMP(md_float3_dot(from, to), -1.0f, 1.0f);
    if (dot < -0.9999f) {
        const md_float3_t basis = fabsf(from.x) < 0.8f ? md_float3_set(1, 0, 0) : md_float3_set(0, 1, 0);
        return md_quat_axis_angle(md_float3_normalize(md_float3_cross(from, basis)), 3.1415926536f);
    }
    const md_float3_t cross = md_float3_cross(from, to);
    return md_quat_normalize({cross.x, cross.y, cross.z, 1.0f + dot});
}

static inline void grab_release(GrabState* state) {
    state->mode = 0;
    state->held[0] = state->held[1] = false;
}

static inline void grab_update(GrabState* state, const GrabHand hands[2], float units_per_meter) {
    for (unsigned i = 0; i < 2; ++i) {
        state->held[i] = hands[i].tracked &&
            hands[i].squeeze >= (state->held[i] ? 0.4f : 0.6f);
    }
    const md_float3_t axis = hands[1].pose.position - hands[0].pose.position;
    const float distance = md_float3_length(axis);
    int mode = state->held[0] ? 1 : (state->held[1] ? 2 : 0);
    if (state->held[0] && state->held[1] && distance >= 0.05f * units_per_meter) mode = 3;
    if (mode != state->mode) {
        state->mode = mode;
        state->anchor_transform = state->transform;
        state->anchor_scale = state->scale;
        if (mode == 1 || mode == 2) {
            state->anchor_hand = hands[mode - 1].pose;
        } else if (mode == 3) {
            state->anchor_center = (hands[0].pose.position + hands[1].pose.position) * 0.5f;
            state->anchor_axis = axis;
            state->anchor_distance = distance;
        }
        return;
    }
    if (mode == 1 || mode == 2) {
        state->transform = pose_matrix(hands[mode - 1].pose, 1.0f) *
                           md_float4x4_inverse(pose_matrix(state->anchor_hand, 1.0f)) *
                           state->anchor_transform;
    } else if (mode == 3) {
        const md_float3_t center = (hands[0].pose.position + hands[1].pose.position) * 0.5f;
        state->scale = MD_CLAMP(state->anchor_scale * distance / state->anchor_distance, 0.05f, 20.0f);
        const md_float4x4_t rotation = md_float4x4_from_quat(rotation_between(state->anchor_axis, axis));
        state->transform = md_float4x4_translate_float3(center) * rotation *
                           md_float4x4_scale_f(state->scale / state->anchor_scale) *
                           md_float4x4_translate_float3(state->anchor_center * -1.0f) *
                           state->anchor_transform;
    }
}

}
