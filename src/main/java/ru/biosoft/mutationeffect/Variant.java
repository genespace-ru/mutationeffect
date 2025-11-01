package ru.biosoft.mutationeffect;

import javax.json.Json;
import javax.json.JsonObject;
import javax.json.JsonObjectBuilder;

public class Variant {
	public String chr;// chromosome name
	public int pos;// 1-based
	
	//Correspond to REF field of VCF 4.2 specification
	//Upper case
	public String ref;
	
	//Single alternative allele (multiple alt alleles from VCF should be split into separate variants)
	//Each base must be one of [ACGTN]
	//VCF missing value '*' is not allowed
	//VCF angle-bracketed string is not allowed
	public String alt;
	
	public String id;//original id (from VCF)
	
	public int autoId; //record number

	public String validate() {
		if(pos < 1)
			return "Invalid position: " + pos;
		if(!ref.matches("[ACGTNacgtn]+"))
			return "Invalid ref: " + ref;
		if(!alt.matches("[ACGTNacgtn]+"))
			return "Invalid alt: " + alt;
		if(id.matches("[;]"))
			return "Invalid id: " + id;
		return null;
	}
	
	public JsonObject toJSON()
	{
		JsonObjectBuilder builder = Json.createObjectBuilder();
		builder
			.add("autoId", autoId)
			.add("id", id)
			.add("chr", chr)
			.add("pos", pos)
			.add("ref", ref)
			.add("alt", alt);
		return builder.build();
	}
}
