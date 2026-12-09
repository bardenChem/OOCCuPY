"""OOCCuPY packing directives routed through the public wrapper API."""
from pathlib import Path
from core.exceptions import ConfigurationError
from core.input import directives
from core.paths import executable_setting, input_path


def _selector(kind: str, value: str) -> tuple[str, int]:
    if kind not in ("index", "ordinal", "serial"):
        raise ConfigurationError("Atom selector must use index, ordinal, or serial")
    return kind, int(value)


def load(cls, filename, project_folder, **kwargs):
    path = input_path(filename)
    content = path.read_bytes()
    project = None
    settings = {}
    source = None
    jobs = []
    for number, keyword, args in directives(path, content=content):
        try:
            if keyword == "PROJECT":
                (value,) = args
                if project is not None:
                    raise ConfigurationError("Duplicate PROJECT")
                project = path.parent / value
            elif keyword in ("FILETYPE", "SEED", "TOLERANCE", "TIMEOUT", "OUTPUT",
                             "EXECUTABLE", "REPLICAS", "PRECISION"):
                (value,) = args
                setting = keyword.lower()
                if setting in settings:
                    raise ConfigurationError(f"Duplicate {keyword}")
                convert = {"seed": int, "replicas": int, "tolerance": float, "timeout": float,
                           "precision": float}
                settings[setting] = convert.get(setting, str)(value)
                if setting == "executable":
                    settings[setting] = executable_setting(value, path.parent)
            elif keyword == "INPUT_TYPE":
                kind, filename, *center = args
                if source is not None or kind != "geometry":
                    raise ConfigurationError("Expected a single INPUT_TYPE geometry")
                source = {"crd_file": input_path(filename, path.parent)}
                if center:
                    source["center"] = center
            elif keyword == "FIXED":
                (filename,) = args
                jobs.append(("Add_Molecule", {
                    "template": input_path(filename, path.parent), "number": 1, "geometry": "fixed",
                }))
            elif keyword == "MOLECULE":
                filename, count = args
                jobs.append(("Add_Molecule", {"template": input_path(filename, path.parent),
                                              "number": int(count), "constraints": []}))
            elif keyword == "CONSTRAINT":
                scope, geometry, *rest = args
                if not jobs or "constraints" not in jobs[-1][1]:
                    raise ConfigurationError("CONSTRAINT must follow a MOLECULE block")
                boundary = rest.index("atoms") if "atoms" in rest else len(rest)
                values = tuple(map(float, rest[:boundary]))
                rule = {"kind": f"{scope} {geometry}", "values": values}
                if boundary < len(rest):
                    rule["atoms"] = list(map(int, rest[boundary + 1:]))
                jobs[-1][1]["constraints"].append(rule)
            elif keyword == "DROPLET":
                filename, mode, count, radius, *center = args
                if mode not in ("number", "density"):
                    raise ConfigurationError("DROPLET requires number or density")
                params = {"template": input_path(filename, path.parent),
                          "number" if mode == "number" else "density":
                              int(count) if mode == "number" else float(count),
                          "radius": float(radius)}
                if center:
                    params["center"] = center
                jobs.append(("Add_Droplet", params))
            elif keyword == "SHELL":
                filename, count, atom, inner, outer, mode, *reference = args
                params = {"template": input_path(filename, path.parent), "number": int(count),
                          "atom": int(atom), "radii": (float(inner), float(outer))}
                if mode == "atom":
                    params["reference"] = _selector(*reference)
                elif mode == "point":
                    params["center"] = reference
                else:
                    raise ConfigurationError("SHELL center must use atom or point")
                jobs.append(("Add_Shell", params))
            elif keyword == "DIRECTED":
                filename, count, atom, distance, radius, kind, index, mode, *rest = args
                params = {"template": input_path(filename, path.parent), "number": int(count),
                          "atom": int(atom), "distance": float(distance),
                          "target_radius": float(radius), "anchor": _selector(kind, index)}
                if mode == "atom":
                    params["direction_atom"] = _selector(*rest[:2])
                    extra = rest[2:]
                elif mode == "vector":
                    params["vector"] = rest[:3]
                    extra = rest[3:]
                else:
                    raise ConfigurationError("DIRECTED requires atom or vector")
                if extra:
                    params["radii"] = tuple(map(float, extra))
                jobs.append(("Add_Directed", params))
            elif keyword == "REPLACE":
                filename, count, atom, radius, cavity_kind, cavity, remove_kind, *remove = args
                params = {"template": input_path(filename, path.parent), "number": int(count),
                          "atom": int(atom), "target_radius": float(radius),
                          "cavity_atom": _selector(cavity_kind, cavity)}
                if "center" in remove:
                    marker = remove.index("center")
                    params["center"] = remove[marker + 1:]
                    remove = remove[:marker]
                if "shell" in remove:
                    marker = remove.index("shell")
                    kind, index, inner, outer = remove[marker + 1:]
                    params.update(anchor=_selector(kind, index), radii=(float(inner), float(outer)))
                    remove = remove[:marker]
                if remove_kind == "residue":
                    chain, residue, insertion, name = remove
                    params["remove"] = remove_kind, (chain, residue, insertion, name)
                else:
                    params["remove"] = remove_kind, tuple(map(int, remove))
                jobs.append(("Replace_Molecule", params))
            else:
                raise ConfigurationError(f"Unknown directive #{keyword}")
        except (TypeError, ValueError, ConfigurationError) as exc:
            raise ConfigurationError(f"{path}:{number}: {exc}") from exc
    wrapper = cls(project_folder or project or Path.cwd() / (path.stem + "_packing"), **kwargs)
    wrapper._input_content = content
    wrapper._input_source = path
    wrapper.Set_Parameters(settings)
    if source is not None:
        wrapper.Set_System(source)
    for method, parameters in jobs:
        getattr(wrapper, method)(parameters)
    wrapper.Render_Input()
    return wrapper
