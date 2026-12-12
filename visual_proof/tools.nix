let
  pin = (builtins.fromJSON (builtins.readFile ../flake.lock)).nodes.nixpkgs.locked;
  pkgs = import (builtins.fetchTree (builtins.removeAttrs pin ["lastModified"])) {};
  fonts = pkgs.writeText "guide-fonts.conf" ''
    <fontconfig>
      <dir>${pkgs.stix-two}/share/fonts</dir>
      <dir>${pkgs.ibm-plex}/share/fonts</dir>
      <dir>${pkgs.dejavu_fonts}/share/fonts</dir>
      <cachedir prefix="xdg">fontconfig</cachedir>
      <alias><family>serif</family><prefer><family>STIX Two Text</family></prefer></alias>
    </fontconfig>
  '';
in pkgs.writeShellApplication {
  name = "build-guide";
  runtimeInputs = with pkgs; [
    firefox geckodriver poppler-utils
    (python3.withPackages (ps: with ps; [ selenium pikepdf ]))
  ];
  text = ''
    export FONTCONFIG_FILE=${fonts} TZ=UTC
    exec python3 build.py "$@"
  '';
}
