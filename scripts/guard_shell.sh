#!/usr/bin/env bash
# Fail-closed shell helpers shared by the file-producing rule shells
# (annot_export, env_export_mixscape, env_export_lda). Source from a rule shell
# after `set -euo pipefail`:
#
#   . scripts/guard_shell.sh
#   tmp=$(mktemp -d "${TMPDIR:-/tmp}/<rule>.XXXXXX")
#   cleanup() { rm -rf "$tmp"; }
#   trap cleanup EXIT
#
# Every helper returns nonzero on failure. The caller clears only its own
# declared output (shape-safe for files, directories and symlinks), stages the
# tool output under TMPDIR, validates it, and publishes atomically with a
# temporary file in the destination directory followed by mv -f.

# Canonicalize a path without requiring python. Symlinks (including relative
# targets and symlinked parents) are resolved with a bounded loop; a
# not-yet-created path is resolved through its existing parent directory.
mx_canonical_path() {
    local p="$1" target dir n=0
    while [ -L "$p" ] && [ "$n" -lt 40 ]; do
        target=$(readlink "$p") || return 1
        case "$target" in
            /*) p="$target" ;;
            *) p="$(dirname "$p")/$target" ;;
        esac
        n=$((n + 1))
    done
    if [ -L "$p" ]; then
        echo "ERROR: cannot resolve path '$1' (symlink loop or more than 40 hops)" >&2
        return 1
    fi
    if [ -d "$p" ]; then
        (cd "$p" && pwd -P)
    else
        dir=$(dirname "$p")
        if [ ! -d "$dir" ]; then
            echo "ERROR: parent directory does not exist for '$1'" >&2
            return 1
        fi
        printf '%s/%s\n' "$(cd "$dir" && pwd -P)" "$(basename "$p")"
    fi
}

# Refuse obviously unsafe output paths (root, home, current directory, dot
# components) before clearing or publishing anything.
mx_assert_safe_output() {
    local p="$1" label="${2:-output path}" can home cwd root
    if [ -z "$p" ]; then
        echo "ERROR: $label must be non-empty" >&2
        return 1
    fi
    case "$p" in
        "."|".."|"~")
            echo "ERROR: refusing to write unsafe $label '$p'" >&2
            return 1
            ;;
    esac
    can=$(mx_canonical_path "$p") || return 1
    if [ -n "${HOME:-}" ]; then
        home=$(mx_canonical_path "$HOME" 2>/dev/null || printf '%s' "$HOME")
    else
        home=""
    fi
    cwd=$(mx_canonical_path "$(pwd -P)") || return 1
    root=$(mx_canonical_path "/") || return 1
    if [ "$can" = "$cwd" ] || [ "$can" = "$root" ] || \
       { [ -n "$home" ] && [ "$can" = "$home" ]; }; then
        echo "ERROR: refusing to write unsafe $label '$p'" >&2
        return 1
    fi
    return 0
}

# Fail closed if an input path equals or lies inside any declared output path,
# or if a declared output lies inside an input directory. Runs before clearing
# stale outputs so a misconfigured input can never be deleted.
mx_guard_input_inside_output() {
    local input="$1" out input_can out_can
    shift
    input_can=$(mx_canonical_path "$input") || {
        echo "ERROR: cannot resolve input path '$input' for output-ownership guard" >&2
        return 1
    }
    for out in "$@"; do
        out_can=$(mx_canonical_path "$out") || {
            echo "ERROR: cannot resolve declared output path '$out' for output-ownership guard" >&2
            return 1
        }
        case "$input_can" in
            "$out_can"|"$out_can"/*)
                echo "ERROR: input '$input' equals or lies inside declared output path '$out'; refusing to clear outputs" >&2
                return 1
                ;;
        esac
        if [ -d "$input_can" ]; then
            case "$out_can" in
                "$input_can"|"$input_can"/*)
                    echo "ERROR: declared output path '$out' lies inside input directory '$input'; refusing to clear outputs" >&2
                    return 1
                    ;;
            esac
        fi
    done
    return 0
}

# Remove one declared file output shape-safely: unlink symlinks without
# following them, remove stale regular files, and refuse a directory where the
# declared file output belongs.
mx_clear_declared_file() {
    local p="$1" label="${2:-declared output}"
    if [ -L "$p" ]; then
        rm -f "$p"
    elif [ -d "$p" ]; then
        echo "ERROR: $label '$p' is a directory where a file is expected; refusing to clear it" >&2
        return 1
    elif [ -e "$p" ]; then
        rm -f "$p"
    fi
    if [ -L "$p" ] || [ -e "$p" ]; then
        echo "ERROR: could not remove stale $label '$p'" >&2
        return 1
    fi
    return 0
}

# Atomically publish one staged regular file into its declared output path.
# The staged copy goes to a uniquely named temporary file in the destination
# directory first, so a directory-shaped destination can never nest the new
# file inside it and a failed copy leaves no partial output. The destination is
# re-checked immediately before mv because mv into a directory succeeds.
mx_publish_staged_file() {
    local src="$1" dest="$2" dir base pub nested_pub
    if [ ! -f "$src" ] || [ -L "$src" ]; then
        echo "ERROR: staged output '$src' is missing or not a regular file" >&2
        return 1
    fi
    if [ -L "$dest" ] || [ -d "$dest" ] || { [ -e "$dest" ] && [ ! -f "$dest" ]; }; then
        echo "ERROR: destination '$dest' exists and is not a regular file; refusing to publish" >&2
        return 1
    fi
    dir=$(dirname "$dest")
    base=$(basename "$dest")
    if [ ! -d "$dir" ] || [ -L "$dir" ]; then
        echo "ERROR: destination directory '$dir' is missing or a symlink" >&2
        return 1
    fi
    pub=$(mktemp "$dir/.${base}.publish.XXXXXX") || return 1
    if ! cp -f "$src" "$pub"; then
        rm -f "$pub"
        echo "ERROR: failed to stage '$src' for '$dest'" >&2
        return 1
    fi
    if ! chmod 0644 "$pub"; then
        rm -f "$pub"
        echo "ERROR: failed to set permissions on staged output for '$dest'" >&2
        return 1
    fi
    if [ -L "$dest" ] || [ -d "$dest" ] || { [ -e "$dest" ] && [ ! -f "$dest" ]; }; then
        rm -f "$pub"
        echo "ERROR: destination '$dest' became a non-regular path before publish" >&2
        return 1
    fi
    if ! mv -f "$pub" "$dest"; then
        rm -f "$pub"
        echo "ERROR: failed to publish staged output '$src' to '$dest'" >&2
        return 1
    fi
    if [ -L "$dest" ] || [ ! -f "$dest" ]; then
        # The destination directory may have been swapped after the pre-mv
        # recheck. Attempt to clean the hidden publish temp from its original
        # path and from a directory destination it may have been moved into.
        if [ -e "$pub" ] || [ -L "$pub" ]; then
            rm -f -- "$pub" 2>/dev/null || :
        fi
        if [ -d "$dest" ] && [ ! -L "$dest" ]; then
            nested_pub="$dest/$(basename "$pub")"
            if [ -e "$nested_pub" ] || [ -L "$nested_pub" ]; then
                rm -f -- "$nested_pub" 2>/dev/null || :
            fi
        fi
        echo "ERROR: published output '$dest' is missing or not a regular file" >&2
        return 1
    fi
    return 0
}
