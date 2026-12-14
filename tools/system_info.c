#include <core/md_allocator.h>
#include <core/md_str.h>
#include <md_infer.h>
#include <md_io.h>
#include <md_system.h>
#include <stdio.h>

int main(int argc, char** argv) {
    if (argc != 2) {
        fprintf(stderr, "Usage: viamd_system_info STRUCTURE\n");
        return 2;
    }
    md_temp_arena_system_init();
    md_str_t path = md_str_from_cstr(argv[1]);
    md_io_format_t format = md_io_format_from_file(path);
    const md_io_format_info_t* info = md_io_format_info(format);
    if (!md_io_format_available(format) || !(info->flags & MD_IO_FLAG_SYSTEM) || !info->system_init) {
        fprintf(stderr, "No available system reader for this file\n");
        return 1;
    }
    md_allocator_i* alloc = md_get_heap_allocator();
    md_system_t system = { .alloc = alloc };
    md_system_state_t state = { .alloc = alloc };
    int result = 1;
    if (!info->system_init(&system, &state, path, NULL)) {
        fprintf(stderr, "Could not load the molecular system\n");
    } else if (!md_system_infer(&system, &state, NULL)) {
        fprintf(stderr, "VIAMD system inference failed\n");
    } else {
        size_t parts[9] = {0}, residues[6] = {0}, particles[3] = {0};
        for (size_t i = 0; i < system.part.count; ++i) {
            unsigned kind = (unsigned)md_system_part_kind(&system, i);
            if (kind < 9) ++parts[kind];
        }
        for (size_t i = 0; i < system.residue.count; ++i) {
            unsigned kind = (unsigned)md_system_residue_kind(&system, i);
            if (kind < 6) ++residues[kind];
        }
        for (size_t i = 0; i < system.atom.count; ++i) {
            unsigned kind = (unsigned)md_system_atom_particle_kind(&system, i);
            if (kind < 3) ++particles[kind];
        }
        printf("KCSC_SYSTEM_INFO={\"atoms\":%zu,"
               "\"parts\":{\"unknown\":%zu,\"non-polymer\":%zu,\"water\":%zu,"
               "\"oligosaccharide\":%zu,\"protein\":%zu,\"dna\":%zu,\"rna\":%zu,"
               "\"nucleic-acid\":%zu,\"polymer\":%zu},"
               "\"residues\":{\"other\":%zu,\"amino-acid\":%zu,\"nucleotide\":%zu,"
               "\"water\":%zu,\"ion\":%zu,\"lipid\":%zu},"
               "\"particles\":{\"atom\":%zu,\"bead\":%zu,\"virtual-site\":%zu}}\n",
               system.atom.count, parts[0], parts[1], parts[2], parts[3], parts[4],
               parts[5], parts[6], parts[7], parts[8], residues[0], residues[1],
               residues[2], residues[3], residues[4], residues[5],
               particles[0], particles[1], particles[2]);
        result = 0;
    }
    md_system_state_free(&state);
    md_system_free(&system);
    return result;
}
