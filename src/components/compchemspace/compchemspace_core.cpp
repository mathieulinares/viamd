#include "compchemspace_core.h"

#include <cmath>
#include <unordered_set>

bool compchemspace_validate_runs(md_json_val_t root, std::string& error) {
    const md_json_val_t cases = md_json_get(root, MD_STR_LIT("cases"));
    if (md_json_type(root) != MD_JSON_TYPE_OBJECT ||
        md_json_type(cases) != MD_JSON_TYPE_ARRAY ||
        md_json_type(md_json_get(root, MD_STR_LIT("references"))) != MD_JSON_TYPE_ARRAY) {
        error = "Expected an object with references and cases arrays";
        return false;
    }
    std::unordered_set<std::string> ids;
    for (md_json_val_t item = md_json_first(cases); md_json_valid(item); item = md_json_next(item)) {
        if (md_json_type(item) != MD_JSON_TYPE_OBJECT) {
            error = "Expected calculation case objects";
            return false;
        }
        for (const char* key : {"id", "execution_status", "family", "task", "software", "system", "ref"}) {
            const md_json_val_t value = md_json_get(item, md_str_from_cstr(key));
            if (md_json_type(value) != MD_JSON_TYPE_STRING || md_json_string_raw(value).len == 0) {
                error = std::string("Missing calculation identity/status field: ") + key;
                return false;
            }
        }
        const md_json_val_t id_value = md_json_get(item, MD_STR_LIT("id"));
        std::string id(md_json_string_raw(id_value).len + 1, '\0');
        id.resize(md_json_string_copy(id.data(), id.size(), id_value));
        if (!ids.emplace(id).second) {
            error = "Duplicate calculation attempt identity";
            return false;
        }
        for (const char* key : {"atoms", "steps", "system_time_s", "execution_time_s", "energy_kwh"}) {
            const md_json_val_t value = md_json_get(item, md_str_from_cstr(key));
            if (md_json_type(value) == MD_JSON_TYPE_NULL) continue;
            double number;
            if (!md_json_f64(&number, value) || !std::isfinite(number) || number < 0.0) {
                error = std::string("Invalid or missing calculation dimension: ") + key;
                return false;
            }
        }
        const md_json_val_t atoms = md_json_get(item, MD_STR_LIT("atoms"));
        int64_t count;
        if (md_json_type(atoms) != MD_JSON_TYPE_NULL && (!md_json_i64(&count, atoms) || count < 1)) {
            error = "Atom count must be a positive integer or null";
            return false;
        }
    }
    error.clear();
    return true;
}
