#!/usr/bin/env bash
# Build a Pages tree with a temporary Git index. Historical sites stay in Git's
# object store without being checked out or copied into the new HTML artifact.
set -euo pipefail
html=$(realpath "${1:?expected documentation artifact}")
ref=${2:?expected source ref}
[[ -f "$html/index.html" && ! -e "$html/versions" && ! -e "$html/bench" ]]
case "$ref" in
    refs/heads/main|refs/heads/develop) tag='' ;;
    refs/tags/v*)
        tag=${ref#refs/tags/}
        [[ "$tag" =~ ^v[0-9]+\.[0-9]+\.[0-9]+([-+][[:alnum:].+-]+)?$ ]] ;;
    *) echo "Unsupported documentation ref: $ref" >&2; exit 1 ;;
esac

source_commit=$(git rev-parse HEAD)
scratch=$(mktemp -d)
trap 'if [[ -f "$scratch/index" ]]; then unlink "$scratch/index"; fi; rmdir "$scratch"' EXIT
export GIT_INDEX_FILE="$scratch/index"
GIT_DIR=$(git rev-parse --absolute-git-dir)
export GIT_DIR
export GIT_WORK_TREE="$html"
git read-tree --empty
git -C "$html" add --force --all -- . ':(exclude).doctrees'
if [[ -n "$tag" ]]; then
    stamp=$(printf '%s\n' "$source_commit" | git hash-object -w --stdin)
    git update-index --add --cacheinfo "100644,$stamp,.source-revision"
fi
artifact=$(git write-tree)
empty=$(git hash-object -w --stdin </dev/null)
pages=refs/heads/gh-pages
for attempt in 1 2 3 4; do
    head=$(git ls-remote --heads origin "$pages")
    parents=()
    if [[ -n "$head" ]]; then
        git fetch --quiet --no-tags origin "$pages"
        base=$(git rev-parse FETCH_HEAD)
        parents=(-p "$base")
    else
        base=''
    fi

    if [[ -n "$tag" ]]; then
        if [[ -n "$base" ]]; then
            git read-tree "$base"
            if git cat-file -e "$base:versions/$tag" 2>/dev/null; then
                archived=$(git show "$base:versions/$tag/.source-revision")
                if [[ "$source_commit" != "$archived" ]]; then
                    echo "$tag is already published from $archived" >&2
                    exit 1
                fi
                echo "$tag already documents $source_commit"
                exit 0
            fi
        else
            git read-tree --empty
        fi
        git read-tree --prefix="versions/$tag/" "$artifact"
    else
        git read-tree "$artifact"
        if [[ -n "$base" ]]; then
            # Tagged manuals and the ASV dashboard have separate publishers.
            for directory in versions bench; do
                if git cat-file -e "$base:$directory" 2>/dev/null; then
                    git read-tree --prefix="$directory/" "$base:$directory"
                fi
            done
            git ls-tree "$base" -- CNAME | git update-index --index-info
        fi
    fi
    git update-index --add --cacheinfo "100644,$empty,.nojekyll"
    tree=$(git write-tree)
    if [[ -n "$base" && "$(git rev-parse "$base^{tree}")" == "$tree" ]]; then
        exit 0
    fi
    commit=$(git commit-tree "$tree" "${parents[@]}" -m "deploy: $source_commit ($ref)")
    if git push origin "$commit:$pages"; then
        exit 0
    fi
    echo "Retrying publication from the current Pages tip ($attempt/4)" >&2
done
exit 1
