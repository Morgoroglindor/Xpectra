; Inno Setup script - builds SpectraViewer_Setup.exe (a normal Windows installer wizard).
; Compiled by BUILD_INSTALLER.bat after PyInstaller has produced dist\SpectraViewer\.
#define AppName "Spectra viewer"
; the version comes from version.py (BUILD_INSTALLER.bat passes /DAppVersion=...); this is only the fallback
#ifndef AppVersion
#define AppVersion "0.10.0"
#endif
#define AppExe "SpectraViewer.exe"

[Setup]
; the same AppId as "UV viewer" 0.1-0.2: installing upgrades it (same folder, old pieces removed below)
AppId={{9C41D2E7-5B3A-4F60-8E1D-2A7B6C9F4E85}
AppName={#AppName}
AppVersion={#AppVersion}
DefaultDirName={autopf}\SpectraViewer
DefaultGroupName=Spectra viewer
UninstallDisplayIcon={app}\{#AppExe}
SetupIconFile=spectraviewer.ico
OutputDir=installer_output
OutputBaseFilename=SpectraViewer_Setup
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
Name: "assoc"; Description: "Open Cary .DSW / .BSW / .BSK / .FBSW / .FDSW files with Spectra viewer when double-clicked"; GroupDescription: "File types:"

[Files]
Source: "dist\SpectraViewer\*"; DestDir: "{app}"; Flags: recursesubdirs createallsubdirs ignoreversion
Source: "README.txt"; DestDir: "{app}"; Flags: ignoreversion

[Icons]
Name: "{autoprograms}\Spectra viewer"; Filename: "{app}\{#AppExe}"
Name: "{autodesktop}\Spectra viewer"; Filename: "{app}\{#AppExe}"; Tasks: desktopicon

[Registry]
Root: HKA; Subkey: "Software\Classes\.dsw\OpenWithProgids"; ValueType: string; ValueName: "SpectraViewer.dsw"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.dsw"; ValueType: string; ValueData: "Cary WinUV scan file"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.dsw\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.dsw\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\.bsw\OpenWithProgids"; ValueType: string; ValueName: "SpectraViewer.bsw"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.bsw"; ValueType: string; ValueData: "Cary WinUV baseline file"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.bsw\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.bsw\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\.fbsw\OpenWithProgids"; ValueType: string; ValueName: "SpectraViewer.fbsw"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.fbsw"; ValueType: string; ValueData: "Cary Eclipse scan file"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.fbsw\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.fbsw\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\.fdsw\OpenWithProgids"; ValueType: string; ValueName: "SpectraViewer.fdsw"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.fdsw"; ValueType: string; ValueData: "Cary Eclipse scan file"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.fdsw\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.fdsw\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\.bsk\OpenWithProgids"; ValueType: string; ValueName: "SpectraViewer.bsk"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.bsk"; ValueType: string; ValueData: "Cary scanning kinetics file"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.bsk\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\SpectraViewer.bsk\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""; Tasks: assoc
; what "UV viewer" 0.1-0.2 registered, removed on install
Root: HKA; Subkey: "Software\Classes\.dsw\OpenWithProgids"; ValueType: none; ValueName: "UVViewer.dsw"; Flags: deletevalue
Root: HKA; Subkey: "Software\Classes\UVViewer.dsw"; ValueType: none; Flags: deletekey
Root: HKA; Subkey: "Software\Classes\.bsw\OpenWithProgids"; ValueType: none; ValueName: "UVViewer.bsw"; Flags: deletevalue
Root: HKA; Subkey: "Software\Classes\UVViewer.bsw"; ValueType: none; Flags: deletekey

[InstallDelete]
; the pieces of "UV viewer" 0.1-0.2 that this version replaces
Type: files; Name: "{app}\UVViewer.exe"
Type: files; Name: "{app}\_internal\uvviewer.ico"
Type: files; Name: "{autoprograms}\UV viewer.lnk"
Type: files; Name: "{autodesktop}\UV viewer.lnk"

[Run]
Filename: "{app}\{#AppExe}"; Description: "Start Spectra viewer now"; Flags: nowait postinstall skipifsilent
