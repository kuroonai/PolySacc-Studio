; Inno Setup script of the Windows installer. Compiled by
; packaging/build_installer.py as:  ISCC /DAppVersion=<version> packaging\windows\polysacc.iss
; It packs the directory dist\polysacc-studio that PyInstaller made.
#ifndef AppVersion
  #define AppVersion "0.0.0"
#endif

[Setup]
AppId={{6C0B7B0E-5B0C-4E52-9C55-3F0D7A5E1C21}
AppName=PolySacc Studio
AppVersion={#AppVersion}
AppPublisher=PolySacc Studio
AppPublisherURL=https://github.com/kuroonai/PolySacc-Studio
DefaultDirName={autopf}\PolySacc Studio
DefaultGroupName=PolySacc Studio
LicenseFile=..\..\LICENSE
OutputDir=..\..\dist
OutputBaseFilename=polysacc-studio-{#AppVersion}-windows-x86_64-setup
Compression=lzma2
SolidCompression=yes
ArchitecturesInstallIn64BitMode=x64compatible
PrivilegesRequiredOverridesAllowed=dialog
ChangesEnvironment=yes
WizardStyle=modern
SetupIconFile=..\icon.ico
WizardSmallImageFile=..\icon_small.bmp
UninstallDisplayIcon={app}\polysacc-studio.exe

[Tasks]
Name: "desktopicon"; Description: "Create a desktop shortcut"; Flags: unchecked
Name: "addtopath"; Description: "Add the command 'polysacc' to the search path"

[Files]
Source: "..\..\dist\polysacc-studio\*"; DestDir: "{app}"; Flags: recursesubdirs ignoreversion

[Icons]
Name: "{group}\PolySacc Studio"; Filename: "{app}\polysacc-studio.exe"
Name: "{group}\Manual"; Filename: "{app}\_internal\polysacc_manual.pdf"
Name: "{group}\Licences of included software"; Filename: "{app}\_internal\THIRD_PARTY_NOTICES.md"
Name: "{autodesktop}\PolySacc Studio"; Filename: "{app}\polysacc-studio.exe"; Tasks: desktopicon

[Registry]
Root: HKA; Subkey: "{code:EnvironmentKey}"; ValueType: expandsz; ValueName: "Path"; \
    ValueData: "{olddata};{app}"; Tasks: addtopath; Check: NotOnPath(ExpandConstant('{app}'))

[Run]
Filename: "{app}\polysacc-studio.exe"; Description: "Start PolySacc Studio"; \
    Flags: nowait postinstall skipifsilent

[Code]
function EnvironmentKey(Param: string): string;
begin
  if IsAdminInstallMode then
    Result := 'SYSTEM\CurrentControlSet\Control\Session Manager\Environment'
  else
    Result := 'Environment';
end;

function NotOnPath(Dir: string): Boolean;
var
  Current: string;
begin
  if not RegQueryStringValue(HKA, EnvironmentKey(''), 'Path', Current) then
    Current := '';
  Result := Pos(';' + Uppercase(Dir) + ';', ';' + Uppercase(Current) + ';') = 0;
end;

// The uninstaller takes the directory off the search path again.
procedure CurUninstallStepChanged(CurUninstallStep: TUninstallStep);
var
  Current, Dir: string;
  Place: Integer;
begin
  if CurUninstallStep <> usPostUninstall then
    exit;
  if not RegQueryStringValue(HKA, EnvironmentKey(''), 'Path', Current) then
    exit;
  Dir := ExpandConstant('{app}');
  Place := Pos(';' + Uppercase(Dir) + ';', ';' + Uppercase(Current) + ';');
  if Place = 0 then
    exit;
  Delete(Current, Place, Length(Dir));
  // and one of the separators beside it
  if Place > 1 then
    Delete(Current, Place - 1, 1)
  else if Copy(Current, 1, 1) = ';' then
    Delete(Current, 1, 1);
  RegWriteExpandStringValue(HKA, EnvironmentKey(''), 'Path', Current);
end;
