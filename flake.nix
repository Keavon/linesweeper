{
  description = "A devShell example";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";
    crane.url = "github:ipetkov/crane";

    rust-overlay = {
      url = "github:oxalica/rust-overlay";
      inputs.nixpkgs.follows = "nixpkgs";
    };

    flake-utils.url = "github:numtide/flake-utils";
    # TODO: can we do this with a buildRustPackage instead? This pulls in an extra
    # rust toolchain and stuff...
    selfci = {
      url = "git+https://radicle.dpc.pw/z2tDzYbAXxTQEKTGFVwiJPajkbeDU.git";
      inputs.nixpkgs.follows = "nixpkgs";
    };
  };

  outputs = { nixpkgs, rust-overlay, flake-utils, crane, selfci, ... }:
    flake-utils.lib.eachDefaultSystem (system:
      let
        overlays = [ rust-overlay.overlays.default ];
        pkgs = import nixpkgs {
          inherit system overlays;
        };
        craneLib = crane.mkLib pkgs;
        kompari = pkgs.callPackage ./nix/kompari.nix { };

        commonArgs = {
          strictDeps = true;
          src = pkgs.lib.fileset.toSource {
            root = ./.;
            fileset = pkgs.lib.fileset.unions [
              (craneLib.fileset.commonCargoSources ./.)
              (pkgs.lib.fileset.fileFilter (f: f.hasExt "snap") ./.)
              ./README.md
            ];
          };
        };
      in
      with pkgs;
      rec {
        packages.default = craneLib.buildPackage (
          commonArgs // {
            cargoArtifacts = craneLib.buildDepsOnly commonArgs;
          }
        );

        checks = {
          linesweeper = packages.default;
        };

        devShells.default = mkShell rec {
          buildInputs = [
            cargo-insta
            cargo-flamegraph
            cargo-fuzz
            cargo-nextest
            cargo-outdated
            cargo-show-asm
            kompari
            selfci.packages.${system}.default
            taplo
            typst
            tinymist
          ];

          nativeBuildInputs = [
            # Provide nightly in the dev-shell for fuzzing support
            # TODO: maybe make fuzzing a separate thing
            rust-bin.nightly.latest.default
          ];

          LD_LIBRARY_PATH = pkgs.lib.makeLibraryPath buildInputs;
        };
      }
    );
}
