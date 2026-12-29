#include "xr_context.h"
#include "xr_input.h"

#include <gfx/gl.h>
#include <core/md_log.h>

#define GLFW_INCLUDE_NONE
#define GLFW_EXPOSE_NATIVE_X11
#define GLFW_EXPOSE_NATIVE_GLX
#include <GLFW/glfw3.h>
#include <GLFW/glfw3native.h>

#define XR_USE_GRAPHICS_API_OPENGL
#define XR_USE_PLATFORM_XLIB
#include <openxr/openxr.h>
#include <openxr/openxr_platform.h>

#include <algorithm>
#include <cstring>
#include <vector>

namespace vr {
namespace {

struct Swapchain {
    XrSwapchain handle = XR_NULL_HANDLE;
    uint32_t width = 0;
    uint32_t height = 0;
    uint32_t framebuffer = 0;
    uint32_t depth = 0;
    std::vector<XrSwapchainImageOpenGLKHR> images;
};

struct Context {
    XrInstance instance = XR_NULL_HANDLE;
    XrSystemId system = XR_NULL_SYSTEM_ID;
    XrSession session = XR_NULL_HANDLE;
    XrSpace space = XR_NULL_HANDLE;
    XrReferenceSpaceType space_type = XR_REFERENCE_SPACE_TYPE_LOCAL;
    XrSessionState state = XR_SESSION_STATE_UNKNOWN;
    bool running = false;
    uint64_t reference_generation = 0;
    bool reference_change_pending = false;
    XrTime reference_change_time = 0;
    bool reported_frame = false;
    Input input = {};
    Swapchain eyes[2];
    Swapchain panel;
};

Context ctx;

bool check(XrResult result, const char* operation) {
    if (XR_SUCCEEDED(result)) return true;
    char name[XR_MAX_RESULT_STRING_SIZE] = {};
    if (ctx.instance != XR_NULL_HANDLE) xrResultToString(ctx.instance, result, name);
    MD_LOG_ERROR("OpenXR: %s failed: %s (%d)", operation, name[0] ? name : "unknown error", (int)result);
    return false;
}

bool create_swapchain(Swapchain& eye, const XrViewConfigurationView& view, int64_t format) {
    eye.width = view.recommendedImageRectWidth;
    eye.height = view.recommendedImageRectHeight;
    XrSwapchainCreateInfo info{XR_TYPE_SWAPCHAIN_CREATE_INFO};
    info.usageFlags = XR_SWAPCHAIN_USAGE_COLOR_ATTACHMENT_BIT;
    info.format = format;
    info.sampleCount = 1;
    info.width = eye.width;
    info.height = eye.height;
    info.faceCount = 1;
    info.arraySize = 1;
    info.mipCount = 1;
    if (!check(xrCreateSwapchain(ctx.session, &info, &eye.handle), "xrCreateSwapchain")) return false;

    uint32_t count = 0;
    if (!check(xrEnumerateSwapchainImages(eye.handle, 0, &count, nullptr), "xrEnumerateSwapchainImages")) return false;
    if (!count) {
        MD_LOG_ERROR("OpenXR: runtime returned an empty swapchain");
        return false;
    }
    eye.images.resize(count, {XR_TYPE_SWAPCHAIN_IMAGE_OPENGL_KHR});
    if (!check(xrEnumerateSwapchainImages(eye.handle, count, &count,
                reinterpret_cast<XrSwapchainImageBaseHeader*>(eye.images.data())), "xrEnumerateSwapchainImages")) return false;

    glGenFramebuffers(1, &eye.framebuffer);
    glGenRenderbuffers(1, &eye.depth);
    glBindRenderbuffer(GL_RENDERBUFFER, eye.depth);
    glRenderbufferStorage(GL_RENDERBUFFER, GL_DEPTH_COMPONENT24, eye.width, eye.height);
    glBindRenderbuffer(GL_RENDERBUFFER, 0);
    return true;
}

bool init_impl(GLFWwindow* window) {
    uint32_t extension_count = 0;
    if (!check(xrEnumerateInstanceExtensionProperties(nullptr, 0, &extension_count, nullptr), "xrEnumerateInstanceExtensionProperties")) return false;
    std::vector<XrExtensionProperties> extensions(extension_count, {XR_TYPE_EXTENSION_PROPERTIES});
    if (!check(xrEnumerateInstanceExtensionProperties(nullptr, extension_count, &extension_count, extensions.data()), "xrEnumerateInstanceExtensionProperties")) return false;
    const auto found = std::find_if(extensions.begin(), extensions.end(), [](const XrExtensionProperties& ext) {
        return strcmp(ext.extensionName, XR_KHR_OPENGL_ENABLE_EXTENSION_NAME) == 0;
    });
    if (found == extensions.end()) {
        MD_LOG_ERROR("OpenXR: runtime does not support XR_KHR_opengl_enable");
        return false;
    }

    const char* enabled_extensions[] = {XR_KHR_OPENGL_ENABLE_EXTENSION_NAME};
    XrInstanceCreateInfo instance_info{XR_TYPE_INSTANCE_CREATE_INFO};
    strcpy(instance_info.applicationInfo.applicationName, "VIAMD");
    instance_info.applicationInfo.applicationVersion = 1;
    strcpy(instance_info.applicationInfo.engineName, "VIAMD");
    instance_info.applicationInfo.engineVersion = 1;
    instance_info.applicationInfo.apiVersion = XR_CURRENT_API_VERSION;
    instance_info.enabledExtensionCount = 1;
    instance_info.enabledExtensionNames = enabled_extensions;
    if (!check(xrCreateInstance(&instance_info, &ctx.instance), "xrCreateInstance")) return false;

    XrSystemGetInfo system_info{XR_TYPE_SYSTEM_GET_INFO};
    system_info.formFactor = XR_FORM_FACTOR_HEAD_MOUNTED_DISPLAY;
    if (!check(xrGetSystem(ctx.instance, &system_info, &ctx.system), "xrGetSystem")) return false;
    XrSystemProperties system_properties{XR_TYPE_SYSTEM_PROPERTIES};
    if (!check(xrGetSystemProperties(ctx.instance, ctx.system, &system_properties), "xrGetSystemProperties")) return false;
    if (system_properties.graphicsProperties.maxLayerCount < 2) {
        MD_LOG_ERROR("OpenXR: runtime supports only one layer; the spatial UI is unavailable");
    }

    PFN_xrGetOpenGLGraphicsRequirementsKHR requirements_fn = nullptr;
    if (!check(xrGetInstanceProcAddr(ctx.instance, "xrGetOpenGLGraphicsRequirementsKHR",
                reinterpret_cast<PFN_xrVoidFunction*>(&requirements_fn)), "xrGetInstanceProcAddr")) return false;
    if (!requirements_fn) {
        MD_LOG_ERROR("OpenXR: OpenGL graphics requirements function is unavailable");
        return false;
    }
    XrGraphicsRequirementsOpenGLKHR requirements{XR_TYPE_GRAPHICS_REQUIREMENTS_OPENGL_KHR};
    if (!check(requirements_fn(ctx.instance, ctx.system, &requirements), "xrGetOpenGLGraphicsRequirementsKHR")) return false;
    GLint major = 0, minor = 0;
    glGetIntegerv(GL_MAJOR_VERSION, &major);
    glGetIntegerv(GL_MINOR_VERSION, &minor);
    const XrVersion version = XR_MAKE_VERSION(major, minor, 0);
    if (version < requirements.minApiVersionSupported || version > requirements.maxApiVersionSupported) {
        MD_LOG_ERROR("OpenXR: current OpenGL version %d.%d is outside the runtime's supported range", major, minor);
        return false;
    }

    Display* display = glfwGetX11Display();
    GLXContext gl_context = glfwGetGLXContext(window);
    GLXFBConfig config = nullptr;
    if (!display || !gl_context || !glfwGetGLXFBConfig(window, &config)) {
        MD_LOG_ERROR("OpenXR: an X11/GLX window and framebuffer configuration are required");
        return false;
    }
    XVisualInfo* visual = glXGetVisualFromFBConfig(display, config);
    if (!visual) {
        MD_LOG_ERROR("OpenXR: no X11 visual for the current GLX framebuffer configuration");
        return false;
    }
    XrGraphicsBindingOpenGLXlibKHR binding{XR_TYPE_GRAPHICS_BINDING_OPENGL_XLIB_KHR};
    binding.xDisplay = display;
    binding.visualid = (uint32_t)visual->visualid;
    binding.glxFBConfig = config;
    binding.glxDrawable = glfwGetGLXWindow(window);
    binding.glxContext = gl_context;
    XFree(visual);
    if (!binding.glxDrawable) {
        MD_LOG_ERROR("OpenXR: no GLX drawable for the current window");
        return false;
    }

    XrSessionCreateInfo session_info{XR_TYPE_SESSION_CREATE_INFO};
    session_info.next = &binding;
    session_info.systemId = ctx.system;
    if (!check(xrCreateSession(ctx.instance, &session_info, &ctx.session), "xrCreateSession")) return false;
    if (!input_initialize(&ctx.input, ctx.instance, ctx.session)) return false;

    uint32_t space_count = 0;
    if (!check(xrEnumerateReferenceSpaces(ctx.session, 0, &space_count, nullptr), "xrEnumerateReferenceSpaces")) return false;
    std::vector<XrReferenceSpaceType> spaces(space_count);
    if (!check(xrEnumerateReferenceSpaces(ctx.session, space_count, &space_count, spaces.data()), "xrEnumerateReferenceSpaces")) return false;
    const auto stage = std::find(spaces.begin(), spaces.end(), XR_REFERENCE_SPACE_TYPE_STAGE);
    const auto local = std::find(spaces.begin(), spaces.end(), XR_REFERENCE_SPACE_TYPE_LOCAL);
    if (stage == spaces.end() && local == spaces.end()) {
        MD_LOG_ERROR("OpenXR: runtime supports neither stage nor local reference space");
        return false;
    }
    XrReferenceSpaceCreateInfo space_info{XR_TYPE_REFERENCE_SPACE_CREATE_INFO};
    space_info.referenceSpaceType = stage != spaces.end() ? *stage : *local;
    ctx.space_type = space_info.referenceSpaceType;
    space_info.poseInReferenceSpace.orientation.w = 1.0f;
    if (!check(xrCreateReferenceSpace(ctx.session, &space_info, &ctx.space), "xrCreateReferenceSpace")) return false;

    uint32_t view_count = 0;
    if (!check(xrEnumerateViewConfigurationViews(ctx.instance, ctx.system, XR_VIEW_CONFIGURATION_TYPE_PRIMARY_STEREO,
                0, &view_count, nullptr), "xrEnumerateViewConfigurationViews")) return false;
    if (view_count != 2) {
        MD_LOG_ERROR("OpenXR: expected two stereo views, got %u", view_count);
        return false;
    }
    XrViewConfigurationView views[2] = {{XR_TYPE_VIEW_CONFIGURATION_VIEW}, {XR_TYPE_VIEW_CONFIGURATION_VIEW}};
    if (!check(xrEnumerateViewConfigurationViews(ctx.instance, ctx.system, XR_VIEW_CONFIGURATION_TYPE_PRIMARY_STEREO,
                2, &view_count, views), "xrEnumerateViewConfigurationViews")) return false;

    uint32_t blend_count = 0;
    if (!check(xrEnumerateEnvironmentBlendModes(ctx.instance, ctx.system, XR_VIEW_CONFIGURATION_TYPE_PRIMARY_STEREO,
                0, &blend_count, nullptr), "xrEnumerateEnvironmentBlendModes")) return false;
    std::vector<XrEnvironmentBlendMode> blend_modes(blend_count);
    if (!check(xrEnumerateEnvironmentBlendModes(ctx.instance, ctx.system, XR_VIEW_CONFIGURATION_TYPE_PRIMARY_STEREO,
                blend_count, &blend_count, blend_modes.data()), "xrEnumerateEnvironmentBlendModes")) return false;
    if (std::find(blend_modes.begin(), blend_modes.end(), XR_ENVIRONMENT_BLEND_MODE_OPAQUE) == blend_modes.end()) {
        MD_LOG_ERROR("OpenXR: runtime does not support opaque stereo composition");
        return false;
    }

    uint32_t format_count = 0;
    if (!check(xrEnumerateSwapchainFormats(ctx.session, 0, &format_count, nullptr), "xrEnumerateSwapchainFormats")) return false;
    std::vector<int64_t> formats(format_count);
    if (!check(xrEnumerateSwapchainFormats(ctx.session, format_count, &format_count, formats.data()), "xrEnumerateSwapchainFormats")) return false;
    const auto rgba = std::find(formats.begin(), formats.end(), GL_SRGB8_ALPHA8);
    if (rgba == formats.end()) {
        MD_LOG_ERROR("OpenXR: runtime does not support GL_SRGB8_ALPHA8 swapchains");
        return false;
    }
    for (unsigned i = 0; i < 2; ++i) {
        if (!create_swapchain(ctx.eyes[i], views[i], *rgba)) return false;
    }
    if (system_properties.graphicsProperties.maxLayerCount >= 2) {
        XrViewConfigurationView panel_view{XR_TYPE_VIEW_CONFIGURATION_VIEW};
        panel_view.recommendedImageRectWidth = std::min(1600u, system_properties.graphicsProperties.maxSwapchainImageWidth);
        panel_view.recommendedImageRectHeight = std::min(1200u, system_properties.graphicsProperties.maxSwapchainImageHeight);
        if (!panel_view.recommendedImageRectWidth || !panel_view.recommendedImageRectHeight) {
            MD_LOG_ERROR("OpenXR: runtime reports an invalid maximum swapchain size");
            return false;
        }
        if (!create_swapchain(ctx.panel, panel_view, *rgba)) return false;
    }
    return true;
}

}

bool initialize(void* glfw_window) {
    if (!glfw_window) {
        MD_LOG_ERROR("OpenXR: no GLFW window");
        return false;
    }
    if (!init_impl(static_cast<GLFWwindow*>(glfw_window))) {
        shutdown();
        return false;
    }
    return true;
}

bool poll_events() {
    if (!ctx.instance) return false;
    XrEventDataBuffer event{XR_TYPE_EVENT_DATA_BUFFER};
    XrResult result;
    while ((result = xrPollEvent(ctx.instance, &event)) == XR_SUCCESS) {
        if (event.type == XR_TYPE_EVENT_DATA_INSTANCE_LOSS_PENDING) {
            MD_LOG_ERROR("OpenXR: instance lost; returning to desktop");
            return false;
        }
        if (event.type == XR_TYPE_EVENT_DATA_REFERENCE_SPACE_CHANGE_PENDING) {
            const auto& change = *reinterpret_cast<const XrEventDataReferenceSpaceChangePending*>(&event);
            if (change.session == ctx.session && change.referenceSpaceType == ctx.space_type) {
                ctx.reference_change_pending = true;
                ctx.reference_change_time = change.changeTime;
            }
        }
        if (event.type == XR_TYPE_EVENT_DATA_SESSION_STATE_CHANGED) {
            const auto& changed = *reinterpret_cast<const XrEventDataSessionStateChanged*>(&event);
            if (changed.session == ctx.session) {
                ctx.state = changed.state;
                if (ctx.state != XR_SESSION_STATE_FOCUSED) input_clear(&ctx.input);
                if (ctx.state == XR_SESSION_STATE_READY) {
                    XrSessionBeginInfo begin{XR_TYPE_SESSION_BEGIN_INFO};
                    begin.primaryViewConfigurationType = XR_VIEW_CONFIGURATION_TYPE_PRIMARY_STEREO;
                    if (!check(xrBeginSession(ctx.session, &begin), "xrBeginSession")) return false;
                    ctx.running = true;
                } else if (ctx.state == XR_SESSION_STATE_STOPPING) {
                    if (!check(xrEndSession(ctx.session), "xrEndSession")) return false;
                    ctx.running = false;
                } else if (ctx.state == XR_SESSION_STATE_EXITING || ctx.state == XR_SESSION_STATE_LOSS_PENDING) {
                    MD_LOG_INFO("OpenXR: session ended; returning to desktop");
                    return false;
                }
            }
        }
        event = {XR_TYPE_EVENT_DATA_BUFFER};
    }
    return result == XR_EVENT_UNAVAILABLE || check(result, "xrPollEvent");
}

bool running() {
    return ctx.running;
}

const ControllerState* controllers() {
    return ctx.input.hands_state;
}

bool frame(RenderEye render_eye, ProcessInput process_input, void* user) {
    if (!ctx.running) return true;
    XrFrameWaitInfo wait{XR_TYPE_FRAME_WAIT_INFO};
    XrFrameState state{XR_TYPE_FRAME_STATE};
    if (!check(xrWaitFrame(ctx.session, &wait, &state), "xrWaitFrame")) return false;
    XrFrameBeginInfo begin{XR_TYPE_FRAME_BEGIN_INFO};
    if (!check(xrBeginFrame(ctx.session, &begin), "xrBeginFrame")) return false;

    if (ctx.reference_change_pending && state.predictedDisplayTime >= ctx.reference_change_time) {
        ++ctx.reference_generation;
        ctx.reference_change_pending = false;
    }
    bool ok = true;
    if (ctx.state == XR_SESSION_STATE_FOCUSED) {
        ok = input_sync(&ctx.input, ctx.space, state.predictedDisplayTime);
    } else {
        input_clear(&ctx.input);
    }
    XrCompositionLayerProjectionView projections[2] = {
        {XR_TYPE_COMPOSITION_LAYER_PROJECTION_VIEW}, {XR_TYPE_COMPOSITION_LAYER_PROJECTION_VIEW}
    };
    XrCompositionLayerProjection layer{XR_TYPE_COMPOSITION_LAYER_PROJECTION};
    XrCompositionLayerQuad quad{XR_TYPE_COMPOSITION_LAYER_QUAD};
    const XrCompositionLayerBaseHeader* layers[] = {
        reinterpret_cast<const XrCompositionLayerBaseHeader*>(&layer),
        reinterpret_cast<const XrCompositionLayerBaseHeader*>(&quad),
    };
    Panel panel;
    panel.available = ctx.panel.handle != XR_NULL_HANDLE;
    bool submit = false;
    bool input_processed = false;
    if (state.shouldRender && ok) {
        XrViewLocateInfo locate{XR_TYPE_VIEW_LOCATE_INFO};
        locate.viewConfigurationType = XR_VIEW_CONFIGURATION_TYPE_PRIMARY_STEREO;
        locate.displayTime = state.predictedDisplayTime;
        locate.space = ctx.space;
        XrViewState view_state{XR_TYPE_VIEW_STATE};
        XrView views[2] = {{XR_TYPE_VIEW}, {XR_TYPE_VIEW}};
        uint32_t count = 0;
        ok = check(xrLocateViews(ctx.session, &locate, &view_state, 2, &count, views), "xrLocateViews");
        const XrViewStateFlags valid = XR_VIEW_STATE_POSITION_VALID_BIT | XR_VIEW_STATE_ORIENTATION_VALID_BIT;
        if (ok && count == 2 && (view_state.viewStateFlags & valid) == valid) {
            const Head head = {
                {(views[0].pose.position.x + views[1].pose.position.x) * 0.5f,
                 (views[0].pose.position.y + views[1].pose.position.y) * 0.5f,
                 (views[0].pose.position.z + views[1].pose.position.z) * 0.5f},
                {views[0].pose.orientation.x, views[0].pose.orientation.y,
                 views[0].pose.orientation.z, views[0].pose.orientation.w},
            };
            if (process_input) process_input(ctx.reference_generation, &head, &panel, user);
            input_processed = true;
            submit = true;
            GLint previous_fbo = 0;
            glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &previous_fbo);
            for (unsigned i = 0; i < 2 && ok; ++i) {
                Swapchain& swapchain = ctx.eyes[i];
                XrSwapchainImageAcquireInfo acquire{XR_TYPE_SWAPCHAIN_IMAGE_ACQUIRE_INFO};
                uint32_t image_index = 0;
                if (!check(xrAcquireSwapchainImage(swapchain.handle, &acquire, &image_index), "xrAcquireSwapchainImage")) {
                    ok = false;
                    break;
                }
                XrSwapchainImageWaitInfo image_wait{XR_TYPE_SWAPCHAIN_IMAGE_WAIT_INFO};
                image_wait.timeout = XR_INFINITE_DURATION;
                const XrResult wait_result = xrWaitSwapchainImage(swapchain.handle, &image_wait);
                const bool waited = wait_result == XR_SUCCESS;
                if (!waited) {
                    if (XR_FAILED(wait_result)) check(wait_result, "xrWaitSwapchainImage");
                    else MD_LOG_ERROR("OpenXR: xrWaitSwapchainImage did not complete (%d)", (int)wait_result);
                    ok = false;
                } else if (image_index >= swapchain.images.size()) {
                    MD_LOG_ERROR("OpenXR: runtime returned an invalid swapchain image index");
                    ok = false;
                } else {
                    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, swapchain.framebuffer);
                    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, swapchain.images[image_index].image, 0);
                    glFramebufferRenderbuffer(GL_DRAW_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_RENDERBUFFER, swapchain.depth);
                    if (glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER) != GL_FRAMEBUFFER_COMPLETE) {
                        MD_LOG_ERROR("OpenXR: swapchain framebuffer is incomplete");
                        ok = false;
                    } else {
                        const XrPosef& pose = views[i].pose;
                        const XrFovf& fov = views[i].fov;
                        Eye eye = {{pose.position.x, pose.position.y, pose.position.z},
                                   {pose.orientation.x, pose.orientation.y, pose.orientation.z, pose.orientation.w},
                                   {(views[0].pose.position.x + views[1].pose.position.x) * 0.5f,
                                    (views[0].pose.position.y + views[1].pose.position.y) * 0.5f,
                                    (views[0].pose.position.z + views[1].pose.position.z) * 0.5f},
                                   {views[0].pose.orientation.x, views[0].pose.orientation.y,
                                    views[0].pose.orientation.z, views[0].pose.orientation.w},
                                   ctx.reference_generation,
                                   fov.angleLeft, fov.angleRight, fov.angleUp, fov.angleDown,
                                   swapchain.width, swapchain.height, swapchain.framebuffer};
                        ok = render_eye && render_eye(eye, i, user);
                        if (!ok) MD_LOG_ERROR("OpenXR: failed to render eye %u", i);
                    }
                }
                if (waited) {
                    XrSwapchainImageReleaseInfo release{XR_TYPE_SWAPCHAIN_IMAGE_RELEASE_INFO};
                    if (!check(xrReleaseSwapchainImage(swapchain.handle, &release), "xrReleaseSwapchainImage")) ok = false;
                }
                projections[i].pose = views[i].pose;
                projections[i].fov = views[i].fov;
                projections[i].subImage.swapchain = swapchain.handle;
                projections[i].subImage.imageRect.extent = {(int32_t)swapchain.width, (int32_t)swapchain.height};
            }
            glBindFramebuffer(GL_DRAW_FRAMEBUFFER, (GLuint)previous_fbo);
            layer.space = ctx.space;
            layer.viewCount = 2;
            layer.views = projections;

            if (ok && panel.visible && panel.source_width && panel.source_height) {
                Swapchain& target = ctx.panel;
                XrSwapchainImageAcquireInfo acquire{XR_TYPE_SWAPCHAIN_IMAGE_ACQUIRE_INFO};
                uint32_t image_index = 0;
                ok = check(xrAcquireSwapchainImage(target.handle, &acquire, &image_index), "xrAcquireSwapchainImage (UI)");
                if (ok) {
                    XrSwapchainImageWaitInfo image_wait{XR_TYPE_SWAPCHAIN_IMAGE_WAIT_INFO};
                    image_wait.timeout = XR_INFINITE_DURATION;
                    const XrResult result = xrWaitSwapchainImage(target.handle, &image_wait);
                    const bool waited = result == XR_SUCCESS;
                    if (!waited) {
                        if (XR_FAILED(result)) check(result, "xrWaitSwapchainImage (UI)");
                        else MD_LOG_ERROR("OpenXR: UI swapchain image wait did not complete (%d)", (int)result);
                        ok = false;
                    } else if (image_index >= target.images.size()) {
                        MD_LOG_ERROR("OpenXR: invalid UI swapchain image index");
                        ok = false;
                    } else {
                        GLint read_fbo = 0, draw_fbo = 0, read_buffer = 0;
                        glGetIntegerv(GL_READ_FRAMEBUFFER_BINDING, &read_fbo);
                        glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &draw_fbo);
                        glBindFramebuffer(GL_READ_FRAMEBUFFER, 0);
                        glGetIntegerv(GL_READ_BUFFER, &read_buffer);
                        glReadBuffer(GL_BACK);
                        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, target.framebuffer);
                        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, target.images[image_index].image, 0);
                        if (glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER) != GL_FRAMEBUFFER_COMPLETE) {
                            MD_LOG_ERROR("OpenXR: UI swapchain framebuffer is incomplete");
                            ok = false;
                        } else {
                            glDrawBuffer(GL_COLOR_ATTACHMENT0);
                            const GLboolean srgb = glIsEnabled(GL_FRAMEBUFFER_SRGB);
                            glDisable(GL_FRAMEBUFFER_SRGB);
                            glBlitFramebuffer(0, 0, (int)panel.source_width, (int)panel.source_height,
                                              0, 0, (int)target.width, (int)target.height,
                                              GL_COLOR_BUFFER_BIT, GL_LINEAR);
                            if (srgb) glEnable(GL_FRAMEBUFFER_SRGB);
                        }
                        glReadBuffer((GLenum)read_buffer);
                        glBindFramebuffer(GL_READ_FRAMEBUFFER, (GLuint)read_fbo);
                        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, (GLuint)draw_fbo);
                    }
                    if (waited) {
                        XrSwapchainImageReleaseInfo release{XR_TYPE_SWAPCHAIN_IMAGE_RELEASE_INFO};
                        if (!check(xrReleaseSwapchainImage(target.handle, &release), "xrReleaseSwapchainImage (UI)")) ok = false;
                    }
                }
                quad.space = ctx.space;
                quad.eyeVisibility = XR_EYE_VISIBILITY_BOTH;
                quad.subImage.swapchain = target.handle;
                quad.subImage.imageRect.extent = {(int32_t)target.width, (int32_t)target.height};
                quad.pose.position = {panel.position[0], panel.position[1], panel.position[2]};
                quad.pose.orientation = {panel.orientation[0], panel.orientation[1], panel.orientation[2], panel.orientation[3]};
                quad.size = {panel.width, panel.height};
            } else {
                panel.visible = false;
            }
        }
    }
    if (ok && !input_processed && process_input) process_input(ctx.reference_generation, nullptr, &panel, user);
    XrFrameEndInfo end{XR_TYPE_FRAME_END_INFO};
    end.displayTime = state.predictedDisplayTime;
    end.environmentBlendMode = XR_ENVIRONMENT_BLEND_MODE_OPAQUE;
    end.layerCount = submit && ok ? (panel.visible ? 2 : 1) : 0;
    end.layers = end.layerCount ? layers : nullptr;
    if (!check(xrEndFrame(ctx.session, &end), "xrEndFrame")) ok = false;
    if (ok && end.layerCount && !ctx.reported_frame) {
        MD_LOG_INFO("OpenXR: stereo frames are being submitted");
        ctx.reported_frame = true;
    }
    return ok;
}

void shutdown() {
    input_destroy_spaces(&ctx.input);
    for (Swapchain& eye : ctx.eyes) {
        if (eye.depth) glDeleteRenderbuffers(1, &eye.depth);
        if (eye.framebuffer) glDeleteFramebuffers(1, &eye.framebuffer);
        if (eye.handle) xrDestroySwapchain(eye.handle);
        eye = {};
    }
    if (ctx.panel.depth) glDeleteRenderbuffers(1, &ctx.panel.depth);
    if (ctx.panel.framebuffer) glDeleteFramebuffers(1, &ctx.panel.framebuffer);
    if (ctx.panel.handle) xrDestroySwapchain(ctx.panel.handle);
    ctx.panel = {};
    if (ctx.space) xrDestroySpace(ctx.space);
    if (ctx.session) xrDestroySession(ctx.session);
    input_destroy_actions(&ctx.input);
    if (ctx.instance) xrDestroyInstance(ctx.instance);
    ctx = {};
}

}
