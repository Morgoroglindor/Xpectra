; Inno Setup script - builds Xpectra_Setup.exe (a normal Windows installer wizard).
; Compiled by BUILD_INSTALLER.bat after PyInstaller has produced dist\Xpectra\.
#define AppName "Xpectra"
; the version comes from version.py (BUILD_INSTALLER.bat passes /DAppVersion=...); this is only the fallback
#ifndef AppVersion
#define AppVersion "0.15.2"
#endif
#define AppExe "Xpectra.exe"

[Setup]
; the same AppId as "UV viewer" 0.1-0.2 and "Spectra viewer" 0.3-0.12: installing upgrades them (same folder, old pieces removed below)
AppId={{9C41D2E7-5B3A-4F60-8E1D-2A7B6C9F4E85}
AppName={#AppName}
AppVersion={#AppVersion}
DefaultDirName={autopf}\Xpectra
DefaultGroupName=Xpectra
UninstallDisplayIcon={app}\{#AppExe}
SetupIconFile=xpectra.ico
OutputDir=installer_output
OutputBaseFilename=Xpectra_Setup
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
ArchitecturesInstallIn64BitMode=x64compatible
; installs for the current user without asking for an administrator password (the user can still choose "all users")
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
DisableProgramGroupPage=yes
ChangesAssociations=yes

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"
#ifndef NOPT
Name: "ptbr"; MessagesFile: "compiler:Languages\BrazilianPortuguese.isl"
#endif

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"
Name: "assoc"; Description: "Open Cary .DSW / .BSW / .BSK / .FBSW / .FDSW files with Xpectra when double-clicked"; GroupDescription: "File types:"

[Files]
Source: "dist\Xpectra\*"; DestDir: "{app}"; Flags: recursesubdirs createallsubdirs ignoreversion
Source: "README.txt"; DestDir: "{app}"; Flags: ignoreversion

[Icons]
Name: "{autoprograms}\Xpectra"; Filename: "{app}\{#AppExe}"
Name: "{autodesktop}\Xpectra"; Filename: "{app}\{#AppExe}"; Tasks: desktopicon

[Registry]
Root: HKA; Subkey: "Software\Classes\.dsw\OpenWithProgids"; ValueType: string; ValueName: "Xpectra.dsw"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.dsw"; ValueType: string; ValueData: "Cary WinUV scan file"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.dsw\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.dsw\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\.bsw\OpenWithProgids"; ValueType: string; ValueName: "Xpectra.bsw"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.bsw"; ValueType: string; ValueData: "Cary WinUV baseline file"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.bsw\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.bsw\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\.fbsw\OpenWithProgids"; ValueType: string; ValueName: "Xpectra.fbsw"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.fbsw"; ValueType: string; ValueData: "Cary Eclipse scan file"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.fbsw\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.fbsw\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\.fdsw\OpenWithProgids"; ValueType: string; ValueName: "Xpectra.fdsw"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.fdsw"; ValueType: string; ValueData: "Cary Eclipse scan file"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.fdsw\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.fdsw\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\.bsk\OpenWithProgids"; ValueType: string; ValueName: "Xpectra.bsk"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.bsk"; ValueType: string; ValueData: "Cary scanning kinetics file"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.bsk\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Xpectra.bsk\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""; Tasks: assoc
; what "Spectra viewer" 0.3-0.12 registered, removed on install
Root: HKA; Subkey: "Software\Classes\.dsw\OpenWithProgids"; ValueType: none; ValueName: "SpectraViewer.dsw"; Flags: deletevalue
Root: HKA; Subkey: "Software\Classes\SpectraViewer.dsw"; ValueType: none; Flags: deletekey
Root: HKA; Subkey: "Software\Classes\.bsw\OpenWithProgids"; ValueType: none; ValueName: "SpectraViewer.bsw"; Flags: deletevalue
Root: HKA; Subkey: "Software\Classes\SpectraViewer.bsw"; ValueType: none; Flags: deletekey
Root: HKA; Subkey: "Software\Classes\.fbsw\OpenWithProgids"; ValueType: none; ValueName: "SpectraViewer.fbsw"; Flags: deletevalue
Root: HKA; Subkey: "Software\Classes\SpectraViewer.fbsw"; ValueType: none; Flags: deletekey
Root: HKA; Subkey: "Software\Classes\.fdsw\OpenWithProgids"; ValueType: none; ValueName: "SpectraViewer.fdsw"; Flags: deletevalue
Root: HKA; Subkey: "Software\Classes\SpectraViewer.fdsw"; ValueType: none; Flags: deletekey
Root: HKA; Subkey: "Software\Classes\.bsk\OpenWithProgids"; ValueType: none; ValueName: "SpectraViewer.bsk"; Flags: deletevalue
Root: HKA; Subkey: "Software\Classes\SpectraViewer.bsk"; ValueType: none; Flags: deletekey
; what "UV viewer" 0.1-0.2 registered, removed on install
Root: HKA; Subkey: "Software\Classes\.dsw\OpenWithProgids"; ValueType: none; ValueName: "UVViewer.dsw"; Flags: deletevalue
Root: HKA; Subkey: "Software\Classes\UVViewer.dsw"; ValueType: none; Flags: deletekey
Root: HKA; Subkey: "Software\Classes\.bsw\OpenWithProgids"; ValueType: none; ValueName: "UVViewer.bsw"; Flags: deletevalue
Root: HKA; Subkey: "Software\Classes\UVViewer.bsw"; ValueType: none; Flags: deletekey

; "Open in Xpectra" on the lab notebook's pages (xpectra://open?server=…&dataset=…)
Root: HKA; Subkey: "Software\Classes\xpectra"; ValueType: string; ValueData: "URL:Xpectra (lab notebook)"; Flags: uninsdeletekey
Root: HKA; Subkey: "Software\Classes\xpectra"; ValueType: string; ValueName: "URL Protocol"; ValueData: ""
Root: HKA; Subkey: "Software\Classes\xpectra\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"
Root: HKA; Subkey: "Software\Classes\xpectra\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""

[InstallDelete]
; the pieces of "Spectra viewer" 0.3-0.12 (the program is called Xpectra since 0.13)
Type: files; Name: "{app}\SpectraViewer.exe"
Type: files; Name: "{app}\_internal\spectraviewer.ico"
Type: files; Name: "{autoprograms}\Spectra viewer.lnk"
Type: files; Name: "{autodesktop}\Spectra viewer.lnk"
; the pieces of "UV viewer" 0.1-0.2 that this version replaces
Type: files; Name: "{app}\UVViewer.exe"
Type: files; Name: "{app}\_internal\uvviewer.ico"
Type: files; Name: "{autoprograms}\UV viewer.lnk"
Type: files; Name: "{autodesktop}\UV viewer.lnk"

[Run]
Filename: "{app}\{#AppExe}"; Description: "Start Xpectra now"; Flags: nowait postinstall skipifsilent
