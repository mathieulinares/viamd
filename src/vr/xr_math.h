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

static inline bool panel_intersection(const Pose& panel, float width, float height, const Pose& aim, md_float2_t* uv) {
    if (width <= 0.0f || height <= 0.0f) return false;
    const md_float4x4_t ray = md_float4x4_inverse(pose_matrix(panel, 1.0f)) * pose_matrix(aim, 1.0f);
    const md_float3_t origin = {ray.col[3].x, ray.col[3].y, ray.col[3].z};
    const md_float3_t direction = {-ray.col[2].x, -ray.col[2].y, -ray.col[2].z};
    if (direction.z >= -0.00001f) return false;
    const float t = -origin.z / direction.z;
    if (t <= 0.0f) return false;
    const float x = origin.x + t * direction.x;
    const float y = origin.y + t * direction.y;
    if (fabsf(x) > width * 0.5f || fabsf(y) > height * 0.5f) return false;
    *uv = {x / width + 0.5f, 0.5f - y / height};
    return true;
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

static inline md_float4x4_t jitter_projection(md_float4x4_t projection, md_float2_t jitter, uint32_t width, uint32_t height) {
    md_float4x4_t offset = md_float4x4_ident();
    offset.elem[3][0] = -2.0f * jitter.x / (float)width;
    offset.elem[3][1] = -2.0f * jitter.y / (float)height;
    return offset * projection;
}

}
