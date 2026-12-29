.PHONY: help check check-full test lint fmt deny cov dist cluster-check cluster-gate

help: ## Show available make targets
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | sort | awk 'BEGIN {FS = ":.*?## "}; {printf "\033[36m%-15s\033[0m %s\n", $$1, $$2}'

check: ## Run fast quality checks (fmt, clippy, loc, nextest, doctest)
	./scripts/check.sh fast

check-full: ## Run full quality gate suite including docs, shear, typos, and deny
	./scripts/check.sh full

test: ## Run workspace tests with cargo-nextest
	cargo nextest run --workspace --all-targets --all-features

lint: ## Run clippy across all workspace targets and features
	cargo clippy --workspace --all-targets --all-features -- -D warnings

fmt: ## Format all Rust code in workspace
	cargo fmt --all

deny: ## Run cargo-deny audit
	cargo deny --all-features check

cov: ## Run test coverage report with cargo-llvm-cov
	cargo llvm-cov nextest --workspace --all-features

dist: ## Build the default x86_64 release archive into dist/ (needs cargo-zigbuild + zig)
	./scripts/release/package.sh x86_64-unknown-linux-gnu x86_64-unknown-linux-gnu x86-64-v2

cluster-check: ## Stream repo to build cluster and run check.sh via srun (MODE=fast|full)
	./scripts/cluster/check-remote.sh $(or $(MODE),fast)

cluster-gate: ## Run paired real-WGS gate on gate cluster (BASE=v0.7.0 CAND=HEAD SPLIT=train)
	./scripts/cluster/gate-remote.sh $(or $(BASE),v0.7.0) $(or $(CAND),HEAD)
