# Use the same nixpkgs revision as the paper.
.PHONY: check update
check update:
	nix shell --impure --expr 'import ./tools.nix' --command build-guide $@
