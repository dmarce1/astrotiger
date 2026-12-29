# Extract only previously recorded quantities. H contains local squared residuals.
BEGIN { FS=","; OFS=","; OFMT="%.10g" }
$1=="QB" && $6!="prime" && $6!="w115_115_95_o" && $6!="w105_105_100_d" && $6!="w120_120_100_o" && $6!="w115_115_105_o" {print $1,$4,$5,$6,$10,$11,$12,$17,$18,$19,$20,$21,$22; next}
$1=="P" && $3=="trace" {
    b=$2
    for (s=0;s<3;s++) {
        p=5+s*291
        t[b]+=$p
        if (!($4+0)) root[b]+=$p
        for (l=0;l<9;l++) {
            for (k=0;k<32;k++) {
                v=$(p+3+l*32+k)
                f[b,k]+=v
                if (!($4+0)) r[b,k]+=v
            }
        }
        cnt[b]++
    }
}
$1=="M" && $3=="trace" {
    b=$2
    for (s=0;s<3;s++)
        for (k=0;k<4;k++) m[b,k]+=$(5+s*4+k)
}
$1=="H" && ($3=="trace" || $3=="w115_115_100_f" || $3=="w100_100_110_d") {
    b=$2
    key=b OFS $3
    for (p=5;p<=NF;p+=4) {
        i=(p-5)/4
        h[key,i]+=$p
        e[key,i]+=$(p+1)
        a[key,i]+=$(p+2)
        last[key]=i
    }
}
END {
    for (b in cnt) {
        print "M",b,cnt[b],m[b,0]/cnt[b],m[b,1]/3,m[b,2]/cnt[b],m[b,3]/3
        printf("P,%s,mean,%.8g",b,t[b]/cnt[b])
        for(k=0;k<32;k++)printf(",%.8g",f[b,k]/cnt[b])
        printf("\nP,%s,root,%.8g",b,root[b]/3)
        for(k=0;k<32;k++)printf(",%.8g",r[b,k]/3)
        print ""
    }
    for (key in last)
        for(i=0;i<=last[key];i++)
            print "H",key,i,h[key,i],e[key,i],a[key,i]
}
