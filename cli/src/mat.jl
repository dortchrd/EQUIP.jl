# =================================================================================================
# MATLAB files: MAT.jl loaded only when a command names a .mat file (`data.mat:S`,
# `--TE @protocol.mat:TE`, `--mask mask.mat:M`), so other commands do not load it, nor the HDF5
# library it brings. Loading MAT loads MRImages' extension for it (MRImagesMATExt), and MRImages
# calls the extension through `invokelatest`, so it works although it is loaded while the command
# runs.
# =================================================================================================

# MAT, by its package id: a dependency of the command line, loaded by `Base.require`.
const _MAT = Base.PkgId(Base.UUID("23992714-dd62-5051-b70f-ba57cb901cac"), "MAT")

# A word that names a MATLAB file: a path ending in .mat, or .mat:NAME, perhaps after `@`.
_namesmat(w::AbstractString) = occursin(r"\.mat(:[A-Za-z][A-Za-z0-9_]*)?$"i, w)

# MAT loaded when one of the command's words names a .mat file.
function _loadmat(words)
    any(_namesmat, words) || return nothing
    return _requiremat()
end

# MAT loaded now (if not already): for a command that names a .mat file, or writes one
# (`equip fit ... --format mat` for NIfTI data).
function _requiremat()
    MRImages._matloaded() && return nothing
    try
        Base.require(_MAT)
    catch e
        throw(ArgumentError("MATLAB files need MAT.jl, which could not be loaded " *
                            "($(sprint(showerror, e)))"))
    end
    return nothing
end
