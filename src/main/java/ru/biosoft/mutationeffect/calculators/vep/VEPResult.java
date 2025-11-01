package ru.biosoft.mutationeffect.calculators.vep;

import javax.json.Json;
import javax.json.JsonObjectBuilder;
import javax.json.JsonValue;

import ru.biosoft.mutationeffect.JSONSerializable;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.data.Transcript;

/*
#Uploaded_variation  SYMBOL  Feature         CANONICAL  PICK  Consequence          HGVSc                    HGVSp                       HGVSg              EXON  INTRON
1                    F10     NM_000504.4     YES        1     stop_gained          NM_000504.4:c.1043G>A    NP_000495.1:p.Trp348Ter     13:g.113149093G>A  8/8   -
1                    F10     NM_001312674.2  -          -     stop_gained          NM_001312674.2:c.911G>A  NP_001299603.1:p.Trp304Ter  13:g.113149093G>A  7/7   -
1                    F10     NM_001312675.2  -          -     3_prime_UTR_variant  NM_001312675.2:c.*34G>A  -                           13:g.113149093G>A  8/8   -

 * 
            self.vep_variation = final.record['Uploaded_variation']
            self.vep_symbol = final.record['SYMBOL']
            self.vep_trans = final.record['Feature']
            self.vep_canonical = final.record['CANONICAL']
            self.vep_pick = final.record['PICK']
            self.vep_consequence = final.record['Consequence'].replace('_variant', '')
            self.hgvs_c = final.record['HGVSc']
            self.hgvs_p = final.record['HGVSp'].replace('%3D', '=')
            self.hgvs_g = final.record['HGVSg']
            self.vep_exon = final.record['EXON']
            self.vep_intron = final.record['INTRON']

 */
public class VEPResult implements JSONSerializable {
	public String variationId;//variant.autoId
	public String geneSymbol;
	public String transcriptId;
	public boolean canonical;//a flag indicating if the transcript is denoted as the canonical transcript for this gene
	public String pick;
	public String vepConsequence;
	public String hgvs_c;
	public String hgvs_p;
	public String hgvs_g;
	public String exon;
	public String intron;
	
	//extra data
	public Variant variant;
	public Transcript transcript;
	public Exception error;

	@Override
	public JsonValue toJSON() {
		JsonObjectBuilder builder = Json.createObjectBuilder()
				.add("geneSymbol", geneSymbol)
		        .add("transcriptId", transcriptId)
		        .add("canonical", canonical)
		        .add("pick", pick)
		        .add("consequence", vepConsequence)
		        .add("hgvs_c", hgvs_c)
		        .add("hgvs_p", hgvs_p)
		        .add("hgvs_g", hgvs_g)
		        .add("exon", exon)
		        .add("intron", intron);
		
		return builder.build();
	}

	@Override
	public void fromJSON(JsonValue json) {
		throw new UnsupportedOperationException();
	}
}
