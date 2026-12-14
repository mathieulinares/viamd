#include <core/md_allocator.h>
#include <core/md_array.h>
#include <file_list.h>
#include <serialization_utils.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>

static void json_string(const char* text) {
    std::cout << '"';
    for (const unsigned char* p = reinterpret_cast<const unsigned char*>(text); *p; ++p) {
        switch (*p) {
        case '"': std::cout << "\\\""; break;
        case '\\': std::cout << "\\\\"; break;
        case '\n': std::cout << "\\n"; break;
        case '\r': std::cout << "\\r"; break;
        case '\t': std::cout << "\\t"; break;
        default:
            if (*p < 0x20) {
                constexpr char hex[] = "0123456789abcdef";
                std::cout << "\\u00" << hex[*p >> 4] << hex[*p & 15];
            } else {
                std::cout << static_cast<char>(*p);
            }
        }
    }
    std::cout << '"';
}

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: viamd_workspace_info WORKSPACE\n";
        return 2;
    }
    std::ifstream input(argv[1], std::ios::binary | std::ios::ate);
    if (!input || input.tellg() < 0 || input.tellg() > 16 * 1024 * 1024) {
        std::cerr << "Cannot read workspace or workspace exceeds 16 MiB\n";
        return 1;
    }
    std::string text(static_cast<size_t>(input.tellg()), '\0');
    input.seekg(0);
    if (!input.read(text.data(), text.size())) {
        std::cerr << "Cannot read complete workspace\n";
        return 1;
    }
    if (text.find('\0') != std::string::npos) {
        std::cerr << "Workspace contains an embedded NUL\n";
        return 1;
    }
    md_temp_arena_system_init();
    md_allocator_i* alloc = md_get_heap_allocator();
    const std::string folder = std::filesystem::absolute(argv[1]).parent_path().string() + "/";
    viamd::deserialization_state_t state = {};
    state.filename = md_str_from_cstr(argv[1]);
    state.text = md_str_from_cstr(text.c_str());
    WorkspaceFiles files = {};
    md_str_t section;
    while (viamd::next_section_header(section, state)) {
        workspace_files_read(&files, state, md_str_from_cstr(folder.c_str()), alloc);
    }
    if (!md_array_size(files.systems)) {
        std::cerr << "Workspace contains no readable system declaration\n";
        md_array_free(files.systems, alloc);
        md_array_free(files.runs, alloc);
        md_array_free(files.inputs, alloc);
        return 1;
    }
    std::cout << "KCSC_WORKSPACE_INFO={\"legacy\":" << (files.legacy ? "true" : "false") << ",\"systems\":[";
    for (size_t i = 0; i < md_array_size(files.systems); ++i) {
        if (i) std::cout << ',';
        std::cout << "{\"id\":" << files.systems[i].id << ",\"atom_count\":" << files.systems[i].atom_count << '}';
    }
    std::cout << "],\"runs\":[";
    for (size_t i = 0; i < md_array_size(files.runs); ++i) {
        if (i) std::cout << ',';
        std::cout << "{\"id\":" << files.runs[i].id << ",\"system\":" << files.runs[i].system
                  << ",\"frame_count\":" << files.runs[i].frame_count << '}';
    }
    std::cout << "],\"inputs\":[";
    for (size_t i = 0; i < md_array_size(files.inputs); ++i) {
        if (i) std::cout << ',';
        const auto& item = files.inputs[i];
        std::cout << "{\"system\":" << item.system << ",\"run\":" << item.run << ",\"role\":" << item.role
                  << ",\"opens_own_run\":" << (item.opens_own_run ? "true" : "false") << ",\"path\":";
        json_string(item.entry.path);
        std::cout << ",\"coordinates\":";
        json_string(item.entry.coordinates);
        std::cout << '}';
    }
    std::cout << "]}\n";
    md_array_free(files.systems, alloc);
    md_array_free(files.runs, alloc);
    md_array_free(files.inputs, alloc);
}
