#pragma once

#include <stdint.h>

namespace vr {

struct ControllerState;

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

struct Head {
    float position[3];
    float orientation[4];
};

struct Panel {
    bool available = false;
    bool visible = false;
    float position[3] = {};
    float orientation[4] = {0, 0, 0, 1};
    float width = 1.5f;
    float height = 1.0f;
    uint32_t source_width = 0;
    uint32_t source_height = 0;
};

using RenderEye = bool (*)(const Eye& eye, unsigned index, void* user);
using ProcessInput = void (*)(uint64_t reference_generation, const Head* head, Panel* panel, void* user);

bool initialize(void* glfw_window);
bool poll_events();
bool frame(RenderEye render_eye, ProcessInput process_input, void* user);
bool running();
// Left and right hands; inactive states are cleared when the session loses focus.
const ControllerState* controllers();
void shutdown();

}
