#pragma once

#include <core/md_vec_math.h>
#include <math.h>
#include <stdint.h>

namespace vr {

struct Pose {
    md_float3_t position;
    md_quat_t orientation;
};

struct Fov {
    float left, right, up, down;
};

struct Rect {
    int x, y;
    uint32_t width, height;
};

static inline Rect fit_mirror(Rect viewport, uint32_t source_width, uint32_t source_height) {
    if (!viewport.width || !viewport.height || !source_width || !source_height) return {viewport.x, viewport.y, 0, 0};
    uint32_t width = viewport.width;
    uint32_t height = viewport.height;
    if ((uint64_t)source_width * height > (uint64_t)source_height * width) {
        height = (uint32_t)((uint64_t)width * source_height / source_width);
    } else {
        width = (uint32_t)((uint64_t)height * source_width / source_height);
    }
    if (!width) width = 1;
    if (!height) height = 1;
    return {viewport.x + (int)((viewport.width - width) / 2),
            viewport.y + (int)((viewport.height - height) / 2), width, height};
}

static inline md_float4x4_t pose_matrix(const Pose& pose, float units_per_meter) {
    md_float4x4_t result = md_float4x4_from_quat(pose.orientation);
    result.col[3] = md_float4_from_float3(pose.position * units_per_meter, 1.0f);
    return result;
}

static inline md_float4x4_t eye_view(const Pose& eye, const Pose& reference,
                                      float units_per_meter, md_float4x4_t desktop_view) {
    const md_float4x4_t relative = md_float4x4_inverse(pose_matrix(reference, units_per_meter)) *
                                   pose_matrix(eye, units_per_meter);
    return md_float4x4_inverse(relative) * desktop_view;
}

// Keep the view rigid for impostor radii; divide its clip distances by the same scale.
static inline md_float4x4_t unscale_view(md_float4x4_t view, float scale) {
    for (int i = 0; i < 4; ++i) {
        view.col[i].x /= scale;
        view.col[i].y /= scale;
        view.col[i].z /= scale;
    }
    return view;
}

static inline md_float4x4_t eye_projection(const Fov& fov, float near_plane, float far_plane) {
    return md_float4x4_frustum(tanf(fov.left) * near_plane, tanf(fov.right) * near_plane,
                               tanf(fov.down) * near_plane, tanf(fov.up) * near_plane,
                               near_plane, far_plane);
}

}
