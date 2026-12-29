#pragma once

#include <stdint.h>

namespace vr {

struct Eye {
    float position[3];
    float orientation[4];
    float reference_position[3];
    float reference_orientation[4];
    uint64_t reference_generation;
    float angle_left, angle_right, angle_up, angle_down;
    uint32_t width, height;
    uint32_t framebuffer;
};

using RenderEye = bool (*)(const Eye& eye, unsigned index, void* user);

bool initialize(void* glfw_window);
bool poll_events();
bool frame(RenderEye render_eye, void* user);
bool running();
void shutdown();

}
