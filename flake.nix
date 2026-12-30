{
  description = "Fast hydropower scheduling with nonlinear hydraulics";
  inputs.nixpkgs.url = "github:NixOS/nixpkgs/419fe0f449b3fbe3bdd53d9840288db4509ec32e";
  inputs.rust-overlay = {
    url = "github:oxalica/rust-overlay";
    inputs.nixpkgs.follows = "nixpkgs";
  };
  inputs.crane.url = "github:ipetkov/crane";
  outputs =
    {
      self,
      nixpkgs,
      rust-overlay,
      crane,
    }:
    let
      systems = [
        "aarch64-darwin"
        "x86_64-darwin"
        "aarch64-linux"
        "x86_64-linux"
      ];
      rustFor =
        system:
        let
          pkgs = import nixpkgs {
            inherit system;
            overlays = [ rust-overlay.overlays.default ];
          };
          toolchain = pkgs.rust-bin.fromRustupToolchainFile ./rust-toolchain.toml;
          craneLib = (crane.mkLib pkgs).overrideToolchain toolchain;
          native = {
            nativeBuildInputs = [
              pkgs.pkg-config
              pkgs.rustPlatform.bindgenHook
            ];
            buildInputs = [ pkgs.scipopt-scip ];
            SCIPOPTDIR = "${pkgs.scipopt-scip}";
          };
        in
        {
          inherit
            pkgs
            toolchain
            craneLib
            native
            ;
        };
      # The tools of python/uv.lock, so that they have the versions of `uv sync`.
      # The musllinux wheels are static and run without a system loader.
      pythonToolsFor =
        pkgs:
        let
          inherit (pkgs) lib;
          arch = pkgs.stdenv.hostPlatform.parsed.cpu.name;
          fits =
            wheel:
            builtins.match (
              if pkgs.stdenv.hostPlatform.isDarwin then
                ".*-(none-any|macosx_[0-9_]*${if arch == "aarch64" then "arm64" else arch})[.]whl"
              else
                ".*-(none-any|.*musllinux_[0-9_]*${arch})[.]whl"
            ) wheel.url != null;
          lock = builtins.fromTOML (builtins.readFile ./python/uv.lock);
          wheels = lib.concatMap (
            package:
            let
              fitting = builtins.filter fits (package.wheels or [ ]);
            in
            lib.optional (fitting != [ ]) (pkgs.fetchurl { inherit (builtins.head fitting) url hash; })
          ) lock.package;
        in
        pkgs.runCommand "straum-python-tools" { nativeBuildInputs = [ pkgs.unzip ]; } ''
          mkdir -p $out/bin $out/lib
          for wheel in ${toString wheels}; do unzip -qo $wheel -d $out/lib; done
          for tool in $out/lib/*.data/scripts/*; do install -m755 $tool $out/bin; done
        '';
      # `nix fmt` and the format check run the same tools with the same settings.
      formatterFor =
        system:
        let
          r = rustFor system;
          inherit (r) pkgs;
          ruff = "${pythonToolsFor pkgs}/bin/ruff";
          # As a store path, a changed setting also renews the cache of treefmt.
          ruffSettings = pkgs.lib.fileset.toSource {
            root = ./python;
            fileset = ./python/pyproject.toml;
          };
        in
        pkgs.treefmt.withConfig {
          settings = {
            tree-root-file = "flake.nix";
            on-unmatched = "debug";
            formatter = {
              rust = {
                command = "${r.toolchain}/bin/rustfmt";
                options = [
                  "--edition"
                  "2024"
                ];
                includes = [ "*.rs" ];
              };
              python = {
                command = ruff;
                options = [
                  "format"
                  "--no-cache"
                  "--config"
                  "${ruffSettings}/pyproject.toml"
                ];
                includes = [
                  "*.py"
                  "*.pyi"
                ];
              };
              nix = {
                command = "${pkgs.nixfmt}/bin/nixfmt";
                includes = [ "*.nix" ];
              };
              toml = {
                command = "${pkgs.taplo}/bin/taplo";
                options = [
                  "format"
                  "--option"
                  "column_width=100"
                ];
                includes = [ "*.toml" ];
              };
            };
          };
        };
    in
    {
      formatter = nixpkgs.lib.genAttrs systems formatterFor;
      devShells = nixpkgs.lib.genAttrs systems (
        system:
        let
          r = rustFor system;
          pkgs = r.pkgs;
        in
        {
          formal = pkgs.mkShell { packages = [ pkgs.elan ]; };
          paper = pkgs.mkShell {
            packages = [
              pkgs.typst
              pkgs.gnumake
            ];
          };
          data = pkgs.mkShell {
            packages = [
              pkgs.git
              (pkgs.python3.withPackages (ps: [ ps.pyyaml ]))
            ];
          };
          default = pkgs.mkShell (
            r.native
            // {
              packages = [
                r.toolchain
                pkgs.cargo-nextest
                pkgs.python3
                pkgs.uv
              ];
              # The Python package runs against the interpreter of this shell.
              UV_PYTHON = "${pkgs.python3}/bin/python3";
              UV_PYTHON_DOWNLOADS = "never";
              RAYON_NUM_THREADS = "1";
              OMP_NUM_THREADS = "1";
              OPENBLAS_NUM_THREADS = "1";
              RUSTUP_TOOLCHAIN = "${r.toolchain}";
            }
          );
        }
      );
      # What CI runs. The Lean proofs need to download mathlib, which a Nix build
      # cannot, so they have their own workflow.
      checks = nixpkgs.lib.genAttrs systems (
        system:
        let
          r = rustFor system;
          inherit (r) pkgs craneLib;
          inherit (pkgs) lib;
          files = lib.fileset;
          sources =
            paths:
            files.toSource {
              root = ./.;
              fileset = files.unions paths;
            };
          rustFiles = [
            ./Cargo.toml
            ./Cargo.lock
            ./rust-toolchain.toml
            ./src
            ./tests
            ./examples
            ./python/Cargo.toml
            ./python/src
          ];
          common = r.native // {
            src = sources rustFiles;
            pname = "straum-checks";
            version = (builtins.fromTOML (builtins.readFile ./Cargo.toml)).package.version;
            strictDeps = true;
            nativeBuildInputs = r.native.nativeBuildInputs ++ [ pkgs.python3 ];
            CARGO_PROFILE = "dev";
            CARGO_PROFILE_DEV_DEBUG = "0";
            CARGO_INCREMENTAL = "0";
            RAYON_NUM_THREADS = "1";
            OMP_NUM_THREADS = "1";
            OPENBLAS_NUM_THREADS = "1";
          };
          withDependencies = common // {
            cargoArtifacts = craneLib.buildDepsOnly (
              common
              // {
                src = craneLib.cleanCargoSource ./.;
                cargoExtraArgs = "--locked --workspace";
              }
            );
          };
          pythonTools = pythonToolsFor pkgs;
        in
        {
          format = pkgs.runCommand "straum-format" { } ''
            cp -r --no-preserve=mode ${self} source
            cd source
            ${lib.getExe (formatterFor system)} --ci --walk filesystem
            touch $out
          '';
          clippy = craneLib.cargoClippy (
            withDependencies
            // {
              doInstallCargoArtifacts = false;
              # `record` compares revisions by hand. Compiling it here keeps it usable.
              cargoClippyExtraArgs = "--workspace --all-targets --features straum/record -- -D warnings";
            }
          );
          # The examples reuse the library that the tests have built.
          rust = craneLib.cargoNextest (
            withDependencies
            // {
              doInstallCargoArtifacts = false;
              cargoNextestExtraArgs = "-p straum";
              postCheck = ''
                cargo run --locked -p straum --example reservoir
                cargo run --locked -p straum --example schedule -- examples/data/cascade.json 10 > /dev/null
              '';
            }
          );
          python = craneLib.mkCargoDerivation (
            withDependencies
            // {
              pname = "straum-python-checks";
              src = sources (
                rustFiles
                ++ [
                  ./python
                  ./scripts
                ]
              );
              buildPhaseCargoCommand = ''
                export PATH=${pythonTools}/bin:$PATH PYTHONPATH=${pythonTools}/lib
                python3 -m unittest scripts/test_benchmark.py
                python3 -m unittest discover -s examples/tokke_vinje -p 'test_*.py'
                cd python
                maturin build --locked --profile dev --auditwheel skip --out dist
                python3 -m zipfile -e dist/*.whl dist
                cp dist/straum/_native* straum/
                rm -r dist
                ruff check
                ty check --python ${pkgs.python3}/bin/python3
                python3 -m pytest -q -p no:cacheprovider
                cd ..
              '';
              doInstallCargoArtifacts = false;
              installPhaseCommand = "touch $out";
            }
          );
          paper = pkgs.runCommand "straum-paper" { nativeBuildInputs = [ pkgs.typst ]; } ''
            typst compile --format pdf --ignore-system-fonts ${sources [ ./paper ]}/paper/paper.typ $out
          '';
        }
      );
      packages = nixpkgs.lib.genAttrs systems (
        system:
        let
          r = rustFor system;
          package = (builtins.fromTOML (builtins.readFile ./Cargo.toml)).package;
          src = r.pkgs.lib.cleanSourceWith {
            src = ./.;
            filter =
              path: type:
              r.craneLib.filterCargoSources path type
              || (r.pkgs.lib.hasSuffix ".json" path && r.pkgs.lib.hasInfix "/examples/data/" path);
          };
          common = r.native // {
            inherit src;
            pname = package.name;
            inherit (package) version;
            strictDeps = true;
          };
          cargoArtifacts = r.craneLib.buildDepsOnly (
            common
            // {
              src = r.craneLib.cleanCargoSource ./.;
            }
          );
        in
        rec {
          straum = r.craneLib.buildPackage (common // { inherit cargoArtifacts; });
          default = straum;
        }
      );
    };
}
