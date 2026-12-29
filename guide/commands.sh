#!/bin/sh
# Writes src/commands.md, the page of all commands, from what `merkat --help`
# says. Run it before mdbook, which does not make the page itself.
#
#     guide/commands.sh [MERKAT]
set -eu

cd "$(dirname "$0")/.."
merkat=${1:-target/release/merkat}
page=guide/src/commands.md

{
    echo "# All commands"
    echo
    echo "This page has the help text of every command. You can read the same text in"
    echo "your terminal with \`merkat <command> --help\`."
    # The names in the list under "Commands:", but for help itself.
    "$merkat" --help | awk '/^Commands:/ {on = 1; next} /^$/ {on = 0} on && $1 != "help" {print $1}' |
        while read -r command; do
            help=$("$merkat" "$command" --help)
            printf '\n## %s\n\n```text\n%s\n```\n' "$command" "$help"
        done
} > "$page.new"
mv "$page.new" "$page"
