{
  description = "OpenSHOP hydropower scheduling library";
  inputs.nixpkgs.url = "github:NixOS/nixpkgs/419fe0f449b3fbe3bdd53d9840288db4509ec32e";
  inputs.rust-overlay = {
    url = "github:oxalica/rust-overlay";
    inputs.nixpkgs.follows = "nixpkgs";
  };
  inputs.crane.url = "github:ipetkov/crane";
  outputs = { self, nixpkgs, rust-overlay, crane }: let
    systems = [ "aarch64-darwin" "x86_64-darwin" "aarch64-linux" "x86_64-linux" ];
    rustFor = system: let
      pkgs = import nixpkgs { inherit system; overlays = [ rust-overlay.overlays.default ]; };
      toolchain = pkgs.rust-bin.fromRustupToolchainFile ./rust-toolchain.toml;
      craneLib = (crane.mkLib pkgs).overrideToolchain toolchain;
      piqp = pkgs.stdenv.mkDerivation {
        pname = "piqp";
        version = "0.8.1";
        src = pkgs.fetchFromGitHub {
          owner = "PREDICT-EPFL";
          repo = "piqp";
          rev = "bcb7c4ea4a0e5396f4f347e084fc77761f5319e6";
          hash = "sha256-Gj9aW17me5U1zRWYA6CBY5AFLCWA380N5DWSxRbdF2Q=";
        };
        nativeBuildInputs = [ pkgs.cmake ];
        buildInputs = [ pkgs.eigen ];
        cmakeFlags = [
          "-DBUILD_TESTS=OFF"
          "-DBUILD_EXAMPLES=OFF"
          "-DBUILD_C_INTERFACE=ON"
          "-DBUILD_SHARED_LIBS=ON"
          "-DBUILD_WITH_TEMPLATE_INSTANTIATION=OFF"
        ];
      };
      native = {
        nativeBuildInputs = [ pkgs.pkg-config pkgs.rustPlatform.bindgenHook ];
        buildInputs = [ pkgs.scipopt-scip piqp ];
        SCIPOPTDIR = "${pkgs.scipopt-scip}";
        PIQP_DIR = "${piqp}";
      };
    in { inherit pkgs toolchain craneLib native; };
  in {
    devShells = nixpkgs.lib.genAttrs systems (system: let
      r = rustFor system;
      pkgs = r.pkgs;
    in {
      formal = pkgs.mkShell { packages = [ pkgs.elan ]; };
      paper = pkgs.mkShell { packages = [ pkgs.typst pkgs.gnumake ]; };
      data = pkgs.mkShell {
        packages = [ pkgs.git (pkgs.python3.withPackages (ps: [ ps.pyyaml ])) ];
      };
      default = pkgs.mkShell (r.native // {
        packages = [ r.toolchain pkgs.cargo-nextest pkgs.python3 pkgs.uv ];
        # The Python package runs against the interpreter of this shell.
        UV_PYTHON = "${pkgs.python3}/bin/python3";
        UV_PYTHON_DOWNLOADS = "never";
        RAYON_NUM_THREADS = "1";
        OMP_NUM_THREADS = "1";
        OPENBLAS_NUM_THREADS = "1";
        RUSTUP_TOOLCHAIN = "${r.toolchain}";
      });
    });
    packages = nixpkgs.lib.genAttrs systems (system: let
      r = rustFor system;
      package = (builtins.fromTOML (builtins.readFile ./Cargo.toml)).package;
      src = r.pkgs.lib.cleanSourceWith {
        src = ./.;
        filter = path: type: r.craneLib.filterCargoSources path type
          || (r.pkgs.lib.hasSuffix ".json" path
            && r.pkgs.lib.hasInfix "/examples/data/" path);
      };
      common = r.native // {
        inherit src;
        pname = package.name;
        inherit (package) version;
        strictDeps = true;
      };
      cargoArtifacts = r.craneLib.buildDepsOnly (common // {
        src = r.craneLib.cleanCargoSource ./.;
      });
    in rec {
      openshop = r.craneLib.buildPackage (common // { inherit cargoArtifacts; });
      default = openshop;
    });
  };
}
