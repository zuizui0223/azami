from review import check, root
import pandas as pd

def cell(row):
    return f"{row.estimate:+.2f} ［{row.lo:+.2f}, {row.hi:+.2f}］".replace('-', '−')

def format_table(t, species, axis, weight, tasks):
    x=t[t.species.str.endswith(species)&t.weight.eq(weight)&t.axis.isin([axis,'Cstar'])]
    table=['| 比較 | 在来域 | 移入域 | 移入 − 在来 |','|---|---:|---:|---:|']
    for key,label in tasks:
        rs=x[x.metric==key].set_index('arm')
        cells=[cell(rs.loc[a]) for a in ('native','introduced','difference')]
        table.append('| '+' | '.join([label]+cells)+' |')
    return '\n'.join(table)

metrics=[('between','地域間'),('between_month_adjusted','地域間・彩度を月調整'),
         ('month_change_between','月調整で地域間の傾きが変わった量'),
         ('within','地域内'),('within_month','同じ地域・同じ月'),
         ('month_change_within','月をそろえたときの地域内の変化'),
         ('within_month_year','同じ地域・同じ月・同じ年'),('grid_month','同じ5°区画・同じ月')]
summer=[('balanced_july','7月の傾き'),('balanced_august','8月の傾き'),('balanced_change','8月 − 7月の傾きの差')]
colour=[('same_cell_year_august_minus_july','平均彩度の差（C*）')]
parts=[('pooled','全体の偏傾き'),('contrib_between','地域間の寄与'),('contrib_months','地域内の月間の寄与'),
       ('contrib_years','同じ地域・月の年間の寄与'),('contrib_local','同じ地域・月・年の中の寄与')]
if __name__=='__main__':
    results=['# 気温季節性・降水季節性と花冠彩度の比較表','[主な結果と図](README.md) · [解析方法](../../date_slopes/README.md)\n\n表の値は点推定と199回の空間再加重による中央95%区間。傾きの単位は気候1標準偏差あたりの写真の花冠彩度 C*。平均彩度の差の単位は C*。特記のない表は両域に共通する気候に重みを置いた。南半球では季節月を半年移動した。']
    for panel,title in [('global','全球'),('EU_NA','欧州と北米')]:
        t,s=check(panel)
        results.append(f'## {title}\n\n[傾きと区間]({panel}/slopes.csv) · [標本数と重み]({panel}/support.csv) · [過去の結果との照合]({panel}/checks.csv)')
        for sp in ['vulgare','arvense']:
            sel=s[(s.weight=='overlap') & s.species.str.endswith(sp)].set_index('arm').loc[['native','introduced']]
            def pair(k):
                return '在来域'+f'{int(sel.loc["native",k]):,}'+'件、移入域'+f'{int(sel.loc["introduced",k]):,}'+'件'
            results.append('### *C. '+sp+'*')
            results.append('全観察は'+pair('records')+'。7月と8月にそれぞれ10件以上ある地域数は在来域・移入域の順に'+
                           '、'.join(str(v) for v in sel.matched_regions)+'。同じ1°区画・同じ年に両月の記録がある比較には'+pair('matched_cell_year_records')+'を使った。')
            for desc,axis,weight,task in [
                ('気温季節性 BIO4 と彩度の偏傾き','BIO4','overlap',metrics),
                ('7月と8月の地域別の重みをそろえた BIO4 の偏傾き','BIO4','overlap',summer),
                ('同じ1°区画・同じ年での8月と7月の彩度差','BIO4','overlap',colour),
                ('気候の重み付けを外した8月と7月の彩度差','BIO4','raw',colour),
                ('気温季節性の傾きの内訳','BIO4','overlap',parts),
                ('降水季節性 BIO15 と彩度の偏傾き','BIO15','overlap',metrics[:2]+metrics[3:5]+metrics[-2:]),
                ('気候の重み付けを外した BIO4 の偏傾き','BIO4','raw',metrics[:2]+metrics[3:5]+metrics[-2:])]:
                results.append('**'+desc+'**')
                results.append(format_table(t,sp,axis,weight,task))
    (root/'tables.md').write_text('\n\n'.join(results)+'\n')
