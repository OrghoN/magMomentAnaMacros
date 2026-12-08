# Create the v2 test release. Run with SOURCE (srt_setup is a shell function):
#   sl7-nova -r <TAG> -- source scripts/create_testrel.sh <TAG> <parent_dir> <name>
TAG=$1; PARENT=$2; NAME=$3
cd "$PARENT" || return 1
if [ -e "$NAME" ]; then echo "create_testrel: $PARENT/$NAME exists, not touching it"; return 1; fi
newrel -t "$TAG" "$NAME" || { echo "create_testrel: newrel FAILED"; return 1; }
cd "$NAME" && srt_setup -a
echo "$TAG" > .base_release_tag_pinned
echo "create_testrel: OK $PARENT/$NAME on $TAG"
