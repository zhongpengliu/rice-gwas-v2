# 旧式显式选项与独立渲染一致。只读取 analysis 环境内的 DejaVu，缓存按任务隔离。
    if (defined($OutPng) || defined($OutPdf)) {
        require Cwd;
        require File::Temp;
        require File::Basename;
        my $env = Cwd::abs_path("$Bin/../../analysis");
        die "Missing Pixi analysis environment\n" unless defined $env;
        my $tool = "$env/bin/rsvg-convert";
        my $fonts = "$env/lib/python3.13/site-packages/matplotlib/mpl-data/fonts/ttf";
        die "Missing Pixi renderer or font\n" unless -x $tool && -s "$fonts/DejaVuSans.ttf";
        my $tmp = File::Temp::tempdir(DIR => File::Basename::dirname(Cwd::abs_path($OutPut)), CLEANUP => 1);
        local $ENV{HOME} = $tmp;
        local $ENV{XDG_CACHE_HOME} = $tmp;
        local $ENV{FONTCONFIG_PATH} = $tmp;
        local $ENV{FONTCONFIG_FILE} = "$tmp/fonts.conf";
        my $xml = $fonts;
        $xml =~ s/&/&amp;/g;
        $xml =~ s/</&lt;/g;
        $xml =~ s/>/&gt;/g;
        open my $cfg, '>', $ENV{FONTCONFIG_FILE} or die "$!";
        print $cfg "<fontconfig><dir>$xml</dir><cachedir prefix='xdg'>fontconfig</cachedir>",
            "<alias><family>Arial</family><prefer><family>DejaVu Sans</family></prefer></alias></fontconfig>";
        close $cfg or die "$!";
        open my $match, '-|', "$env/bin/fc-match", '-f', '%{file}', 'Arial' or die "$!";
        my $font = <$match>;
        close $match or die "$!";
        die "Unexpected font\n" unless defined $font && $font eq "$fonts/DejaVuSans.ttf";
        for my $fmt (qw(png pdf)) {
            next if $fmt eq "png" && !defined($OutPng);
            next if $fmt eq "pdf" && !defined($OutPdf);
            my $name = $OutPut;
            $name =~ s/\.svg$/.$fmt/;
            die "Output exists: $name\n" if -e $name || -l $name;
            system($tool, "--format", $fmt, "--background-color", "white", "--output", $name, "--", $OutPut) == 0
                or die "rsvg-convert failed for $name\n";
            die "Missing export $name\n" unless -s $name;
        }
    }
}
else {
    print $svg->xmlify();
}
print "ALL done\n";
