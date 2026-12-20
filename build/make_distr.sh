#!/bin/sh
# the next line restarts using wish \
exec cg source "$0" ${1+"$@"}

# currently, this script can only update a genomecomb distribution
# it expects dirtcl to be present at $dest

if {[llength $argv] > 2} {
	error "format is make_distr.sh ?-dest dest?"
}

#
# Copyright (c) by Peter De Rijk (VIB - University of Antwerp)
# See the file "license.txt" for information on usage and redistribution of
# this file, and for a DISCLAIMER OF ALL WARRANTIES.
#

# find appdir
# -----------
set script [file join [pwd] [info script]]
while 1 {
	if {[catch {set script [file join [pwd] [file readlink $script]]}]} break
}
if {[file isdir $script]} {
	set scriptdir $script
} else {
	set scriptdir [file dir $script]
}
if {[file tail $scriptdir] eq "build"} {
	set appdir [file dir $scriptdir]
} else {
	set appdir $scriptdir
}

# parse arguments
# ---------------

set version 0.2.0

set dest ""
set genomecomb ""
set arch linux-x86_64
foreach {key value} $argv {
	switch $key {
		-genomecomb {set genomecomb $value}
		-dest {set dest $value}
		default {error "unknown option, must be one off: -dest, -genomecomb"}
	}
}
if {$arch eq "linux-x86_64"} {
	set archsuffix ""
} else {
	set archsuffix "-linux-ix86"
}

if {$dest eq ""} {
	set dest $::env(HOME)/build/readsaber-$version-$arch
}
if {$genomecomb eq ""} {
	set genomecomb [file dir $dest]/genomecomb-0.115.0-$arch
}
if {![file exists $genomecomb]} {
	error "genomecomb binary directory ($genomecomb) not found"
	if {![file exists $genomecomb/cg]} {
		error "genomecomb binary directory ($genomecomb) exists, but is not a genomecomb appdir"
	}
}

# make distribution
# -----------------
puts "build readsaber distribution in $dest (based on $genomecomb)"
if {[file exists $dest]} {
	file delete -force $dest.old
	file rename $dest $dest.old
}
set builddir [file dir $genomecomb]
mkdir $dest
foreach file [dirglob $genomecomb *] {
	if {$file in {extra whitelists}} continue
	puts "Copying $file"
	file copy -force $genomecomb/$file $dest
}

# add extras
puts "Put dirR in extras"
mkdir $dest/extras
file copy $builddir/dirR-4.2.1-linux-x86_64 $dest/extra
mklink $dest/extra/dirR-4.2.1-linux-x86_64/bin/R $dest/extra/dirR
mklink $dest/extra/dirR-4.2.1-linux-x86_64/bin/R $dest/extra/dirR-4.2.1
mklink $dest/extra/dirR-4.2.1-linux-x86_64/bin/Rscript $dest/extra/dirRscript-4.2.1
mklink $dest/extra/dirR-4.2.1-linux-x86_64/bin/Rscript $dest/extra/dirRscript
puts "Put minimap2 in extras"
file copy $builddir/minimap2-2.31-linux-x86_64 $dest/extra
mklink $dest/extra/minimap2-2.31-linux-x86_64/minimap2 $dest/extra/minimap2
mklink $dest/extra/minimap2-2.31-linux-x86_64/minimap2 $dest/extra/minimap2-2.31
puts "Put bwa in extras"
file copy $builddir/bwa-0.7.19-linux-x86_64 $dest/extra
mklink $dest/extra/bwa-0.7.19-linux-x86_64 $dest/extra/bwa
mklink $dest/extra/bwa-0.7.19-linux-x86_64 $dest/extra/bwa-0.7.19

# Install readsaber files
puts "Installing readsaber files"
cd $appdir
file delete -force $dest/annotations $dest/help
file copy -force readsaber readsaber.tcl readsaber_makerefdir readsaber_makerefdir.tcl README.md annotations help $dest
file copy -force {*}[glob bin/*] $dest/bin

cd $dest/bin
exec wget https://github.com/eclarke/komplexity/releases/download/v0.3.6/kz-v0.3.6-linux.zip
exec unzip kz-v0.3.6-linux.zip
file delete kz-v0.3.6-linux.zip

puts "Made $dest"
