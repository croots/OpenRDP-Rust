{
  description = "OpenRDP: a Rust reimplementation of RDP recombination detection";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";
  };

  outputs =
    { self, nixpkgs }:
    let
      systems = [
        "x86_64-linux"
        "aarch64-linux"
        "x86_64-darwin"
        "aarch64-darwin"
      ];
      forAllSystems = f: nixpkgs.lib.genAttrs systems (system: f (import nixpkgs { inherit system; }));

      # Patched copies of the bundled third-party binaries. On NixOS the
      # prebuilt executables need their interpreter/RPATH rewritten; this also
      # makes the assets available to the Rust runtime through a stable path.
      threeSeq =
        pkgs:
        pkgs.stdenv.mkDerivation {
          pname = "openrdp-3seq";
          version = "unversioned";
          src = ./reference/openrdp/bin/3Seq;
          nativeBuildInputs = [ pkgs.autoPatchelfHook ];
          buildInputs = [ pkgs.stdenv.cc.cc.lib ];
          dontConfigure = true;
          dontBuild = true;
          installPhase = ''
            runHook preInstall
            mkdir -p $out/bin $out/share/openrdp/3Seq
            install -m755 3seq.Unix $out/bin/3seq
            install -m644 myPvalueTable $out/share/openrdp/3Seq/myPvalueTable
            install -m644 LICENSE.md $out/share/openrdp/3Seq/LICENSE.md
            runHook postInstall
          '';
        };

      geneconv =
        pkgs:
        pkgs.stdenv.mkDerivation {
          pname = "openrdp-geneconv";
          version = "unversioned";
          src = ./reference/openrdp/bin/GENECONV;
          nativeBuildInputs = [ pkgs.autoPatchelfHook ];
          buildInputs = [ pkgs.stdenv.cc.cc.lib ];
          dontConfigure = true;
          dontBuild = true;
          installPhase = ''
            runHook preInstall
            mkdir -p $out/bin $out/share/openrdp/GENECONV
            install -m755 geneconv.Unix $out/bin/geneconv
            install -m644 LICENSE.md $out/share/openrdp/GENECONV/LICENSE.md
            runHook postInstall
          '';
        };

      # Python environment used to run the reference implementation and to
      # generate golden outputs for the Rust port.
      pythonFor =
        pkgs:
        pkgs.python312.withPackages (ps: [
          ps.numpy
          ps.scipy
          ps.h5py
          ps.pytest
        ]);

      # Environment variables that point the reference implementation and the
      # Rust binary at the patched external binaries.
      assetEnv = pkgs: ''
        export OPENRDP_3SEQ_BIN=${threeSeq pkgs}/bin/3seq
        export OPENRDP_3SEQ_TABLE=${threeSeq pkgs}/share/openrdp/3Seq/myPvalueTable
        export OPENRDP_GENECONV_BIN=${geneconv pkgs}/bin/geneconv
      '';
    in
    {
      packages = forAllSystems (pkgs: {
        openrdp = pkgs.rustPlatform.buildRustPackage {
          pname = "openrdp";
          version = "0.1.0";
          src = nixpkgs.lib.cleanSourceWith {
            src = ./.;
            filter =
              path: type:
              let
                base = baseNameOf path;
              in
              !(builtins.elem base [
                "target"
                ".git"
                "reference"
              ])
              && !(nixpkgs.lib.hasPrefix "result" base);
          };
          cargoLock.lockFile = ./Cargo.lock;
          doCheck = false;
          nativeBuildInputs = [ pkgs.makeWrapper ];
          postInstall = ''
            mv $out/bin/openrdp $out/bin/openrdp-unwrapped
            makeWrapper $out/bin/openrdp-unwrapped $out/bin/openrdp \
              --set OPENRDP_3SEQ_BIN ${threeSeq pkgs}/bin/3seq \
              --set OPENRDP_3SEQ_TABLE ${threeSeq pkgs}/share/openrdp/3Seq/myPvalueTable \
              --set OPENRDP_GENECONV_BIN ${geneconv pkgs}/bin/geneconv
          '';
          meta = {
            description = "Rust reimplementation of RDP recombination detection";
            license = nixpkgs.lib.licenses.gpl3Plus;
            mainProgram = "openrdp";
          };
        };
        default = self.packages.${pkgs.stdenv.hostPlatform.system}.openrdp;
      });

      devShells = forAllSystems (pkgs: {
        default = pkgs.mkShell {
          name = "openrdp-dev";
          packages = [
            pkgs.rustc
            pkgs.cargo
            pkgs.clippy
            pkgs.rustfmt
            pkgs.rust-analyzer
            pkgs.pkg-config
            (pythonFor pkgs)
            pkgs.hyperfine
            (threeSeq pkgs)
            (geneconv pkgs)
          ];
          shellHook = ''
            export PYTHONPATH="$PWD/reference''${PYTHONPATH:+:$PYTHONPATH}"
            ${assetEnv pkgs}
            echo "openrdp dev shell"
            echo "  rust:   $(rustc --version)"
            echo "  python: $(python3 --version)"
          '';
        };
      });

      checks = forAllSystems (pkgs: {
        rust = self.packages.${pkgs.stdenv.hostPlatform.system}.openrdp;
      });

      formatter = forAllSystems (pkgs: pkgs.nixfmt);
    };
}
