package ru.biosoft.mutationeffect;

import javax.json.Json;
import javax.json.JsonObject;
import javax.json.JsonObjectBuilder;

public class Variant {
	public String chr;// chromosome name
	public int pos;// 0-based
	
	//Unlike REF field of VCF 4.2 specification padding bases are not included
	//Upper case
	//ref[0] corresponds to pos
	//for insertion ref is empty and pos corresponds to the base just before insertion
	//if insertion to the very begining of chromosome, pos = -1
	public String ref;
	
	//Single alternative allele (multiple alt alleles from VCF should be split into separate variants)
	//Each base must be one of [ACGTN]
	//VCF missing value '*' is not allowed
	//VCF angle-bracketed string is not allowed
	//Upper case
	public String alt;
	
	public String id;//original id (from VCF)
	
	public int autoId; //record number

	public boolean isSingleNucleotide()
	{
		return ref.length() == 1 && alt.length() == 1;
	}
	
	public boolean isInsertion()
	{
		return ref.isEmpty();
	}
	
	public boolean isDeletion()
	{
		return alt.isEmpty();
	}
	
	public boolean isBlockSubstitution()
	{
		return (ref.length() > 1 && alt.length()>=1) || ( ref.length()  >= 1 && alt.length() > 1);
	}
	
	public void trimPadding()
	{
		int i = 0;
		while(i < ref.length() && i < alt.length() && ref.charAt(i) == alt.charAt(i))
			i++;
		if(i > 0)
		{
			ref = ref.substring(i);
			alt = alt.substring(i);
			if(ref.isEmpty())
				pos += (i-1);//become insertion, should point to the base before insertion
			else
				pos += i;
		}
		
		i=0;
		while(i < ref.length() && i < alt.length() && ref.charAt(ref.length()-1-i) == alt.charAt(alt.length()-1-i))
			i++;
		if(i>0)
		{
			ref = ref.substring(0,ref.length()-i);
			alt = alt.substring(0, alt.length()-i);
			if(ref.isEmpty())//become insertion, should point to the base before insertion
				pos--;
		}
		
	}
	
	public String validate() {
		if(ref.isEmpty() && alt.isEmpty())
			return "ref = alt";
		if(isInsertion())
		{
			if(pos < -1)
				return "Invalid position: " + pos;
		}
		else
		{
			if(pos < 0)
				return "Invalid position: " + pos;
		}
		if(!ref.matches("[ACGTN]*"))
			return "Invalid ref: " + ref;
		if(!alt.matches("[ACGTN]*"))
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
